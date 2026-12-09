#include "../../../main/jobs/mfsimagesjob.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <optional>
#include <string>
#include <vector>

#include <aocommon/fits/fitsreader.h>
#include <aocommon/fits/fitswriter.h>
#include <aocommon/image.h>
#include <aocommon/polarization.h>

#include <boost/test/data/monomorphic.hpp>
#include <boost/test/data/test_case.hpp>
#include <boost/test/unit_test.hpp>

#include <schaapcommon/math/convolution.h>
#include <schaapcommon/threading/threadpool.h>

#include "../../../io/imagefilename.h"
#include "../../../main/settings.h"
#include "../../../scheduling/threadedscheduler.h"
#include "../../../structures/outputchannelinfo.h"

using aocommon::Polarization;

namespace wsclean {

namespace {

constexpr size_t kWidth = 64;
constexpr size_t kHeight = 48;
constexpr size_t kNChannels = 3;
constexpr size_t kNDdPsfs = 2;
constexpr double kPixelScale = 1.0e-3;

Settings MakeSettings(const std::string& prefix, size_t n_threads, bool deconvolve) {
  Settings settings;
  settings.prefix_name = prefix;
  settings.trimmed_image_width = kWidth;
  settings.trimmed_image_height = kHeight;
  settings.pixel_scale_x = kPixelScale;
  settings.pixel_scale_y = kPixelScale;
  settings.channels_out = kNChannels;
  // XY makes imaginary images as well, and YX is then combined with XY.
  settings.polarizations = {Polarization::XX, Polarization::XY, Polarization::YX, Polarization::YY};
  settings.deconvolution_iteration_count = deconvolve ? 100 : 0;
  settings.apply_primary_beam = true;
  settings.save_psf_pb = true;
  settings.thread_count = n_threads;
  return settings;
}

void WriteImage(const std::string& name, size_t channel, const aocommon::Image& image) {
  aocommon::FitsWriter writer;
  writer.SetImageDimensions(kWidth, kHeight, 0.0, 0.5, kPixelScale, kPixelScale);
  writer.SetFrequency(100.0e6 + channel * 10.0e6, 10.0e6);
  writer.Write(name, image.Data());
}

// A Gaussian with a width that differs per channel, so that the fitted beam depends on the
// weighting of the channels.
aocommon::Image MakePsf(size_t channel) {
  aocommon::Image image(kWidth, kHeight);
  const double sigma = 2.0 + 0.5 * channel;
  for (size_t y = 0; y != kHeight; ++y) {
    for (size_t x = 0; x != kWidth; ++x) {
      const double dx = static_cast<double>(x) - kWidth / 2.0;
      const double dy = static_cast<double>(y) - kHeight / 2.0;
      image[y * kWidth + x] =
          static_cast<float>(std::exp(-(dx * dx + dy * dy) / (2.0 * sigma * sigma)));
    }
  }
  return image;
}

// Values that differ per image and pixel. Every 7th pixel is NaN in beam corrected images, as
// happens outside the beam.
aocommon::Image MakeImage(size_t seed, bool with_nans) {
  aocommon::Image image(kWidth, kHeight);
  uint32_t state = 12345u + 977u * seed;
  for (size_t i = 0; i != image.Size(); ++i) {
    state = state * 1664525u + 1013904223u;
    // The upper 24 bits of the 32 bit state (state >> 8 is state / 2^8), divided by 2^24
    // (1u << 24), are a value in [0, 1) that a float holds exactly.
    image[i] = static_cast<float>(state >> 8) / static_cast<float>(1u << 24) - 0.5f;
    if (with_nans && i % 7 == 0) {
      image[i] = std::nanf("");
    }
  }
  return image;
}

// Writes the channel images that the MfsImagesJob reads.
void WriteChannelImages(const Settings& settings) {
  size_t seed = 0;
  for (size_t channel = 0; channel != kNChannels; ++channel) {
    for (size_t direction = 0; direction != kNDdPsfs; ++direction) {
      const std::string prefix = ImageFilename::GetPSFPrefix(settings, channel, 0, direction);
      WriteImage(prefix + "-psf.fits", channel, MakePsf(channel + direction));
      WriteImage(prefix + "-psf-pb.fits", channel, MakePsf(channel + direction));
    }
    // Only some of the 16 beam elements exist, as happens with a scalar beam.
    const std::string beam_prefix = ImageFilename::GetBeamPrefix(settings, channel, 0);
    for (const char* suffix : {"-0", "-15"}) {
      WriteImage(beam_prefix + suffix + ".fits", channel, MakeImage(++seed, false));
    }
    for (const aocommon::PolarizationEnum polarization : settings.polarizations) {
      for (const bool is_imaginary : {false, true}) {
        if (is_imaginary && !Polarization::IsComplex(polarization)) {
          continue;
        }
        const std::string prefix =
            ImageFilename::GetPrefix(settings, polarization, channel, 0, is_imaginary);
        for (const std::string suffix : {"dirty", "residual", "model", "image"}) {
          WriteImage(prefix + "-" + suffix + ".fits", channel, MakeImage(++seed, false));
          WriteImage(prefix + "-" + suffix + "-pb.fits", channel, MakeImage(++seed, true));
        }
      }
    }
  }
}

std::vector<OutputChannelInfo> MakeInfoPerChannel() {
  std::vector<OutputChannelInfo> info_per_channel(kNChannels);
  for (size_t channel = 0; channel != kNChannels; ++channel) {
    info_per_channel[channel].weight = 1.0 + channel;
    info_per_channel[channel].theoreticBeamSize = 2.0 * kPixelScale;
  }
  return info_per_channel;
}

OutputChannelInfo RunMfsImagesJob(const Settings& settings,
                                  const std::vector<OutputChannelInfo>& info_per_channel) {
  // The job takes the number of threads from the thread pool, WSClean also sets this at start-up.
  schaapcommon::ThreadPool::GetInstance().SetNThreads(settings.thread_count);
  OutputChannelInfo info_for_mfs;
  info_for_mfs.centralPsfIndex = 1;
  OutputChannelInfo result_info;
  ThreadedScheduler scheduler(1, settings);
  scheduler.Run(MfsImagesJob(0, info_per_channel, info_for_mfs, kNDdPsfs),
                [&](MfsImagesJob::Result& result) { result_info = result.info_for_mfs; });
  scheduler.Finish();
  return result_info;
}

// The names of the MFS images, without the prefix.
std::vector<std::string> MfsImageNames(const Settings& settings) {
  std::vector<std::string> names;
  const auto add = [&](const std::string& prefix, const std::string& suffix) {
    names.emplace_back(prefix.substr(settings.prefix_name.size()) + suffix);
  };
  // The PSFs are only made with deconvolution.
  const bool deconvolve = settings.deconvolution_iteration_count != 0;
  for (size_t direction = 0; deconvolve && direction != kNDdPsfs; ++direction) {
    const std::string prefix = ImageFilename::GetMFSPrefix(settings, Polarization::XX, 0,
                                                           ImageFilenameType::Psf, direction);
    add(prefix, "-psf.fits");
    add(prefix, "-psf-pb.fits");
  }
  const std::string beam_prefix =
      ImageFilename::GetMFSPrefix(settings, Polarization::XX, 0, ImageFilenameType::Beam);
  for (const std::string suffix : {"-0.fits", "-15.fits"}) {
    add(beam_prefix, suffix);
  }
  for (const aocommon::PolarizationEnum polarization :
       {Polarization::XX, Polarization::XY, Polarization::YY}) {
    for (const bool is_imaginary : {false, true}) {
      if (is_imaginary && !Polarization::IsComplex(polarization)) {
        continue;
      }
      const std::string prefix = ImageFilename::GetMFSPrefix(
          settings, polarization, 0,
          is_imaginary ? ImageFilenameType::Imaginary : ImageFilenameType::Normal);
      const std::vector<std::string> suffixes =
          deconvolve ? std::vector<std::string>{"dirty", "residual", "model", "image"}
                     : std::vector<std::string>{"dirty", "image"};
      for (const std::string& suffix : suffixes) {
        add(prefix, "-" + suffix + ".fits");
        if (suffix != "dirty") {
          add(prefix, "-" + suffix + "-pb.fits");
        }
      }
    }
  }
  return names;
}

std::vector<float> ReadImageData(const std::string& name) {
  aocommon::FitsReader reader(name);
  std::vector<float> image_data(reader.ImageWidth() * reader.ImageHeight());
  reader.Read(image_data.data());
  return image_data;
}

// Compares bit for bit, because the beam corrected images contain NaN pixels, which never compare
// equal as floats.
bool BitwiseEqual(const std::vector<float>& a, const std::vector<float>& b) {
  return a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(float)) == 0;
}

// Restores the number of threads of the thread pool afterwards, also when a check fails.
struct ThreadPoolFixture {
  ThreadPoolFixture() : previous_n_threads(schaapcommon::ThreadPool::GetInstance().NThreads()) {
    // Making the FFTW planner thread safe is required when rendering
    // MFS images in parallel. WSClean also does it at start-up.
    schaapcommon::math::MakeFftwfPlannerThreadSafe();
  }
  ~ThreadPoolFixture() { schaapcommon::ThreadPool::GetInstance().SetNThreads(previous_n_threads); }
  const size_t previous_n_threads;
};

// Checks the MFS image of XX with the suffix against the average of the channel images, weighted
// with the weights of the channels, leaving out the NaN pixels of each channel.
void CheckWeightedAverage(const Settings& settings,
                          const std::vector<OutputChannelInfo>& info_per_channel,
                          const std::string& suffix) {
  std::vector<double> sum(kWidth * kHeight, 0.0);
  std::vector<double> weight_sum(kWidth * kHeight, 0.0);
  for (size_t channel = 0; channel != kNChannels; ++channel) {
    const std::string prefix =
        ImageFilename::GetPrefix(settings, Polarization::XX, channel, 0, false);
    const std::vector<float> image = ReadImageData(prefix + "-" + suffix + ".fits");
    for (size_t i = 0; i != image.size(); ++i) {
      if (std::isfinite(image[i])) {
        sum[i] += image[i] * info_per_channel[channel].weight;
        weight_sum[i] += info_per_channel[channel].weight;
      }
    }
  }
  const std::string mfs_prefix =
      ImageFilename::GetMFSPrefix(settings, Polarization::XX, 0, ImageFilenameType::Normal);
  const std::vector<float> mfs_image = ReadImageData(mfs_prefix + "-" + suffix + ".fits");
  for (size_t i = 0; i != mfs_image.size(); ++i) {
    BOOST_TEST_CONTEXT(suffix << " pixel " << i) {
      if (weight_sum[i] == 0.0) {
        BOOST_CHECK(std::isnan(mfs_image[i]));
      } else {
        const double expected = sum[i] / weight_sum[i];
        BOOST_CHECK_SMALL(mfs_image[i] - expected, 1.0e-6 * std::max(1.0, std::abs(expected)));
      }
    }
  }
}

}  // namespace

BOOST_AUTO_TEST_SUITE(mfs_images_job)

// Makes the MFS images with one thread and with eight, with and without deconvolution, and checks
// that they are the same, and that they are the weighted averages of the channel images.
BOOST_DATA_TEST_CASE_F(ThreadPoolFixture, parallel_tasks_match_one_thread,
                       boost::unit_test::data::make({true, false}), deconvolve) {
  const std::string prefix = deconvolve ? "tmfsimagesjob" : "tmfsimagesjob-dirty";
  const Settings serial = MakeSettings(prefix + "-serial", 1, deconvolve);
  const Settings parallel = MakeSettings(prefix + "-parallel", 8, deconvolve);
  WriteChannelImages(serial);
  WriteChannelImages(parallel);
  const std::vector<OutputChannelInfo> info_per_channel = MakeInfoPerChannel();

  const OutputChannelInfo serial_info = RunMfsImagesJob(serial, info_per_channel);
  const OutputChannelInfo parallel_info = RunMfsImagesJob(parallel, info_per_channel);

  if (deconvolve) {
    // The beam of the central PSF is fitted and used for the restored images.
    BOOST_CHECK(std::isfinite(serial_info.beamMaj));
    BOOST_CHECK_EQUAL(parallel_info.beamMaj, serial_info.beamMaj);
    BOOST_CHECK_EQUAL(parallel_info.beamMin, serial_info.beamMin);
    BOOST_CHECK_EQUAL(parallel_info.beamPA, serial_info.beamPA);
  }

  for (const std::string& name : MfsImageNames(serial)) {
    BOOST_TEST_CONTEXT(name) {
      BOOST_REQUIRE(std::filesystem::exists(serial.prefix_name + name));
      BOOST_REQUIRE(std::filesystem::exists(parallel.prefix_name + name));
      BOOST_CHECK(BitwiseEqual(ReadImageData(serial.prefix_name + name),
                               ReadImageData(parallel.prefix_name + name)));
    }
  }
  // Beam elements without channel images are skipped.
  BOOST_CHECK(!std::filesystem::exists(parallel.prefix_name + "-MFS-beam-1.fits"));

  // The beam corrected images have NaN pixels.
  const std::string averaged = deconvolve ? "residual" : "image";
  CheckWeightedAverage(parallel, info_per_channel, averaged);
  CheckWeightedAverage(parallel, info_per_channel, averaged + "-pb");
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace wsclean
