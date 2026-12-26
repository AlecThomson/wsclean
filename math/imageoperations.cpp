#include "imageoperations.h"

#include "polarizationframe.h"
#include "../io/fitsiomutex.h"
#include "../io/wscfitswriter.h"

#include "../main/settings.h"

#include "../math/renderer.h"

#include <algorithm>
#include <filesystem>
#include <memory>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

#include <aocommon/logger.h>
#include <aocommon/fits/fitsreader.h>
#include <aocommon/fits/fitswriter.h>
#include <aocommon/units/angle.h>

#include <schaapcommon/math/restoreimage.h>
#include <schaapcommon/fitters/gaussianfitter.h>
#include <schaapcommon/threading/dynamicfor.h>
#include <schaapcommon/threading/recursivefor.h>
#include <schaapcommon/threading/staticfor.h>
#include <schaapcommon/threading/threadpool.h>

using aocommon::Logger;
using aocommon::units::Angle;

namespace wsclean::math {
namespace {

void FitBeamSize(const Settings& settings, double& bMaj, double& bMin, double& bPA,
                 const aocommon::Image& image, double beamEstimate) {
  Logger::Info << "Fitting beam...\n";
  if (settings.circular_beam) {
    bMaj = beamEstimate;
    schaapcommon::fitters::Fit2DCircularGaussianCentred(image.Data(), image.Width(), image.Height(),
                                                        bMaj, settings.beam_fitting_box_size);
    bMin = bMaj;
    bPA = 0.0;
  } else {
    const bool skip_negatives = !settings.fit_beam_with_negatives;
    const schaapcommon::math::Ellipse ellipse = schaapcommon::fitters::Fit2DGaussianCentred(
        image.Data(), skip_negatives, image.Width(), image.Height(), beamEstimate,
        settings.beam_fitting_box_size, false);
    bMaj = ellipse.major;
    bMin = ellipse.minor;
    bPA = ellipse.position_angle;
  }
  bMaj = bMaj * 0.5 * (settings.pixel_scale_x + settings.pixel_scale_y);
  bMin = bMin * 0.5 * (settings.pixel_scale_x + settings.pixel_scale_y);
}

// The number of channel images that MakeMFSImage() reads at once, limited by the threads, the
// channels and max_read_memory. At least one image is read at a time, also when it doesn't fit.
size_t NParallelReads(size_t n_threads, size_t image_size, size_t n_channels,
                      size_t max_read_memory) {
  const size_t image_bytes = std::max<size_t>(1, image_size * sizeof(float));
  const size_t memory_limit = max_read_memory / image_bytes;
  if (memory_limit == 0) {
    Logger::Warn << "Warning: one channel image takes more memory than is available for making "
                    "an MFS image, reading it anyway.\n";
  }
  return std::max<size_t>(1, std::min({n_threads, n_channels, memory_limit}));
}

// Adds the channel images, each weighted by its channel's weight, to mfs_image and weight_image,
// reading n_parallel_reads images at a time. Each pixel sums the channels in order, so the result
// doesn't depend on the batching. Returns the frequency range of each channel image.
std::vector<std::pair<double, double>> AddChannelImages(
    const std::vector<std::string>& names, const std::vector<OutputChannelInfo>& info_per_channel,
    size_t n_parallel_reads, aocommon::Image& mfs_image, aocommon::UVector<double>& weight_image) {
  // Several MFS images can be made at once, so the loops below use the shared RecursiveFor, see
  // RecursiveFor::GetSharedInstance().
  const std::shared_ptr<schaapcommon::RecursiveFor> recursive_for =
      schaapcommon::RecursiveFor::GetSharedInstance();
  const size_t size = mfs_image.Size();
  std::vector<aocommon::UVector<float>> channel_images(n_parallel_reads);
  std::vector<std::pair<double, double>> bands(names.size());
  for (size_t batch_start = 0; batch_start < names.size(); batch_start += n_parallel_reads) {
    const size_t batch_end = std::min(batch_start + n_parallel_reads, names.size());
    schaapcommon::DynamicFor<size_t>().Run(batch_start, batch_end, [&](size_t channel) {
      std::lock_guard read_lock(io::FitsIOMutex());
      aocommon::FitsReader reader(names[channel]);
      assert(reader.ImageWidth() * reader.ImageHeight() == size);
      const double start_frequency = reader.Frequency() - reader.Bandwidth() * 0.5;
      const double end_frequency = reader.Frequency() + reader.Bandwidth() * 0.5;
      bands[channel] = {start_frequency, end_frequency};
      aocommon::UVector<float>& image = channel_images[channel - batch_start];
      image.resize(size);
      reader.Read(image.data());
    });
    schaapcommon::StaticFor<size_t>().Run(0, size, [&](size_t start, size_t end) {
      for (size_t channel = batch_start; channel != batch_end; ++channel) {
        const double weight = info_per_channel[channel].weight;
        const aocommon::UVector<float>& image = channel_images[channel - batch_start];
        for (size_t i = start; i != end; ++i) {
          if (std::isfinite(image[i])) {
            mfs_image[i] += image[i] * weight;
            weight_image[i] += weight;
          }
        }
      }
    });
  }
  return bands;
}

}  // namespace

void CorrectImagesForMuellerMatrix(const aocommon::HMC4x4& mueller_correction,
                                   std::array<aocommon::Image*, 4>& images) {
  assert(images[0] && images[1] && images[2] && images[3]);
  assert(images[0]->Width() == images[1]->Width() && images[0]->Height() == images[1]->Height());
  assert(images[0]->Width() == images[2]->Width() && images[0]->Height() == images[2]->Height());
  assert(images[0]->Width() == images[3]->Width() && images[0]->Height() == images[3]->Height());

  float* a = images[0]->Data();
  float* b = images[1]->Data();
  float* c = images[2]->Data();
  float* d = images[3]->Data();

  for (size_t i = 0; i != images[0]->Size(); ++i) {
    double stokes_values[4] = {*a, *b, *c, *d};
    aocommon::Vector4 v;
    aocommon::polarization::StokesToLinear(stokes_values, v.data());
    v = mueller_correction * v;
    aocommon::polarization::LinearToStokes(v.data(), stokes_values);
    *a = stokes_values[0];
    ++a;
    *b = stokes_values[1];
    ++b;
    *c = stokes_values[2];
    ++c;
    *d = stokes_values[3];
    ++d;
  }
}

void CorrectDualImagesForMuellerMatrix(const aocommon::HMC4x4& mueller_correction,
                                       std::array<aocommon::Image*, 2>& images) {
  assert(images[0] && images[1]);
  assert(images[0]->Width() == images[1]->Width() && images[0]->Height() == images[1]->Height());

  float* a = images[0]->Data();
  float* b = images[1]->Data();

  for (size_t i = 0; i != images[0]->Size(); ++i) {
    const aocommon::Vector4 v = mueller_correction * aocommon::Vector4{*a, 0.0, 0.0, *b};
    *a = v[0].real();
    ++a;
    *b = v[3].real();
    ++b;
  }
}

void DetermineBeamSize(const Settings& settings, double& bMaj, double& bMin, double& bPA,
                       double& bTheoretical, const aocommon::Image& image, double initialEstimate) {
  bTheoretical = initialEstimate;
  if (settings.gaussian_taper_beam_size != 0.0) {
    if (settings.gaussian_taper_beam_size > bTheoretical) {
      bTheoretical = settings.gaussian_taper_beam_size;
      Logger::Debug << "Beam is tapered; using " << Angle::ToNiceString(bTheoretical)
                    << " as initial value in PSF fitting.\n";
    }
  }
  if (settings.manual_beam_major_size != 0.0) {
    bMaj = settings.manual_beam_major_size;
    bMin = settings.manual_beam_minor_size;
    bPA = settings.manual_beam_pa;
  } else if (settings.fitted_beam) {
    FitBeamSize(settings, bMaj, bMin, bPA, image,
                bTheoretical * 2.0 / (settings.pixel_scale_x + settings.pixel_scale_y));
    Logger::Info << "Done fitting beam: major=" + Angle::ToNiceString(bMaj) +
                        ", minor=" + Angle::ToNiceString(bMin) +
                        ", PA=" + Angle::ToNiceString(bPA) +
                        ", theoretical=" + Angle::ToNiceString(bTheoretical) + ".\n";
  } else if (settings.theoretic_beam) {
    bMaj = bTheoretical;
    bMin = bTheoretical;
    bPA = 0.0;
    Logger::Info << "Beam size is " << Angle::ToNiceString(bTheoretical) << '\n';
  } else {
    bMaj = std::numeric_limits<double>::quiet_NaN();
    bMin = std::numeric_limits<double>::quiet_NaN();
    bPA = std::numeric_limits<double>::quiet_NaN();
  }
}

void MakeMFSImage(const Settings& settings, const std::vector<OutputChannelInfo>& info_per_channel,
                  OutputChannelInfo& mfs_info, const std::string& suffix, size_t interval_index,
                  aocommon::Polarization pol, ImageFilenameType image_type,
                  std::optional<size_t> direction_index, size_t max_read_memory) {
  const std::string suffix_with_extension = suffix.empty() ? ".fits" : '-' + suffix + ".fits";
  std::vector<std::string> names;
  for (size_t ch = 0; ch != settings.channels_out; ++ch) {
    const std::string prefix =
        ImageFilename::GetPrefix(image_type, settings, pol, ch, interval_index, direction_index);
    names.emplace_back(prefix + suffix_with_extension);
    // In the case of beam images, not all 16 beam images might be present, so
    // immediately leave in that case.
    if (image_type == ImageFilenameType::Beam && !std::filesystem::exists(names.back())) {
      return;
    }
  }

  // Several MFS images can be made at once, so their FITS I/O is serialized.
  std::unique_lock fits_lock(io::FitsIOMutex());
  aocommon::FitsReader first_reader(names.front());
  fits_lock.unlock();
  aocommon::FitsWriter writer = WSCFitsWriter(first_reader).Writer();
  aocommon::Image mfs_image(first_reader.ImageWidth(), first_reader.ImageHeight(), 0.0f);
  aocommon::UVector<double> weight_image(mfs_image.Size(), 0.0);
  const size_t n_parallel_reads = NParallelReads(schaapcommon::ThreadPool::GetInstance().NThreads(),
                                                 mfs_image.Size(), names.size(), max_read_memory);
  const std::vector<std::pair<double, double>> bands =
      AddChannelImages(names, info_per_channel, n_parallel_reads, mfs_image, weight_image);
  double lowest_freq = bands.front().first;
  double highest_freq = bands.front().second;
  double weight_sum = 0.0;
  for (size_t ch = 0; ch != names.size(); ++ch) {
    lowest_freq = std::min(lowest_freq, bands[ch].first);
    highest_freq = std::max(highest_freq, bands[ch].second);
    weight_sum += info_per_channel[ch].weight;
  }
  for (size_t i = 0; i != mfs_image.Size(); ++i) {
    mfs_image[i] /= weight_image[i];
  }

  if (image_type == ImageFilenameType::Psf) {
    const double pixel_scale = std::min(settings.pixel_scale_x, settings.pixel_scale_y);
    const double smallest_theoretic_beam_size =
        std::max(SmallestTheoreticBeamSize(info_per_channel), pixel_scale);

    DetermineBeamSize(settings, mfs_info.beamMaj, mfs_info.beamMin, mfs_info.beamPA,
                      mfs_info.theoreticBeamSize, mfs_image, smallest_theoretic_beam_size);
  }
  if (std::isfinite(mfs_info.beamMaj)) {
    writer.SetBeamInfo(mfs_info.beamMaj, mfs_info.beamMin, mfs_info.beamPA);
  } else {
    writer.SetNoBeamInfo();
  }

  std::string mfs_name(
      ImageFilename::GetMFSPrefix(settings, pol, interval_index, image_type, direction_index) +
      suffix_with_extension);
  Logger::Info << "Writing " << mfs_name << "...\n";
  writer.SetFrequency((lowest_freq + highest_freq) * 0.5, highest_freq - lowest_freq);
  writer.SetExtraKeyword("WSCIMGWG", weight_sum);
  writer.RemoveExtraKeyword("WSCCHANS");
  writer.RemoveExtraKeyword("WSCCHANE");
  std::lock_guard write_lock(io::FitsIOMutex());
  writer.Write(mfs_name, mfs_image.Data());
}

void RenderMFSImage(const Settings& settings, const OutputChannelInfo& mfs_info,
                    size_t interval_index, aocommon::Polarization pol, bool is_imaginary,
                    bool is_pb_corrected) {
  const size_t size = settings.trimmed_image_width * settings.trimmed_image_height;

  ImageFilenameType filename_type =
      is_imaginary ? ImageFilenameType::Imaginary : ImageFilenameType::Normal;
  const std::string mfs_prefix(
      ImageFilename::GetMFSPrefix(settings, pol, interval_index, filename_type));
  const std::string postfix = is_pb_corrected ? "-pb.fits" : ".fits";
  std::unique_lock fits_lock(io::FitsIOMutex());
  aocommon::FitsReader residual_reader(mfs_prefix + "-residual" + postfix);
  aocommon::FitsReader model_reader(mfs_prefix + "-model" + postfix);
  aocommon::UVector<float> image(size), model_image(size);
  residual_reader.Read(image.data());
  model_reader.Read(model_image.data());
  fits_lock.unlock();

  double beam_maj = mfs_info.beamMaj;
  double beam_min, beam_pa;
  std::string beam_str;
  if (std::isfinite(beam_maj)) {
    beam_min = mfs_info.beamMin;
    beam_pa = mfs_info.beamPA;
    beam_str = "(beam=" + Angle::ToNiceString(beam_min) + "-" + Angle::ToNiceString(beam_maj) +
               ", PA=" + Angle::ToNiceString(beam_pa) + ")";
  } else {
    beam_str = "(beam is neither fitted nor estimated -- using delta scales!)";
    beam_maj = 0.0;
    beam_min = 0.0;
    beam_pa = 0.0;
  }
  bool has_warned = false;
  for (float& v : model_image) {
    if (!std::isfinite(v) || std::fabs(v) > 1.0e9) {
      if (!has_warned) {
        Logger::Warn << "Warning: Some beam corrected model components in " << mfs_prefix
                     << "-model" << postfix << " are NaN or of extremely high flux (> 10^9). "
                     << "They are not restored into " << mfs_prefix << "-image" << postfix
                     << ". This can be caused by an undefined or zero beam inside the FOV. Be sure "
                        "to check the individual model images to see whether the MFS image is as "
                        "expected.\n";
        has_warned = true;
      }
      v = 0.0;
    }
  }
  // Several MFS images can be made at once, so the loops below use the shared RecursiveFor, see
  // RecursiveFor::GetSharedInstance().
  const std::shared_ptr<schaapcommon::RecursiveFor> recursive_for =
      schaapcommon::RecursiveFor::GetSharedInstance();
  schaapcommon::math::RestoreImage(image.data(), model_image.data(), settings.trimmed_image_width,
                                   settings.trimmed_image_height, beam_maj, beam_min, beam_pa,
                                   settings.pixel_scale_x, settings.pixel_scale_y);
  Logger::Info << "Rendered the sources into " << mfs_prefix << "-image" << postfix << " "
               << beam_str << ".\n";

  Logger::Info << "Writing " << mfs_prefix << "-image" << postfix << "...\n";
  aocommon::FitsWriter image_writer(residual_reader);
  CopyPolarizationFrame(residual_reader, image_writer);
  fits_lock.lock();
  image_writer.Write(mfs_prefix + "-image" + postfix, image.data());
}

}  // namespace wsclean::math
