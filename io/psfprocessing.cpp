#include "psfprocessing.h"

#include <algorithm>
#include <cmath>
#include <string>

#include <aocommon/logger.h>

#include <schaapcommon/facets/facet.h>
#include <schaapcommon/math/resampler.h>

#include "imagefilename.h"

#include "../system/compat.h"
#include "../math/imageoperations.h"

namespace wsclean {

void SaveUvImage(const aocommon::Image& image, double normalization_factor,
                 const std::string& prefix, WSCFitsWriter& writer) {
  const size_t width = image.Width();
  const size_t height = image.Height();
  aocommon::Image real_uv(width, height);
  aocommon::Image imag_uv(width, height);
  schaapcommon::math::Resampler fft(width, height, width, height, 1);
  fft.SingleFT(image.Data(), real_uv.Data(), imag_uv.Data());
  // Factors of 2 involved: because of SingleFT()
  // (also one from the fact that normF excludes a factor of two?)
  real_uv *= normalization_factor / std::sqrt(0.5 * width * height);
  imag_uv *= normalization_factor / std::sqrt(0.5 * width * height);
  writer.WriteUV(prefix + "-real.fits", real_uv);
  writer.WriteUV(prefix + "-imag.fits", imag_uv);
}

bool ProcessFullPsf(const Settings& settings, const FullPsfInfo& psf,
                    const std::function<WSCFitsWriter(const OutputChannelInfo&)>& create_writer,
                    aocommon::Image& image, OutputChannelInfo& channel_info) {
  Settings local_settings(settings);
  local_settings.trimmed_image_width = image.Width();
  local_settings.trimmed_image_height = image.Height();
  const size_t central_index =
      local_settings.trimmed_image_width / 2 +
      (local_settings.trimmed_image_height / 2) * local_settings.trimmed_image_width;

  // When imaging with dd psfs, facet corrections are applied, so correct for
  // this. di psfs do not receive facet corrections and do not require this
  // multiplication.
  if (psf.is_dd_psf && settings.UseFacetCorrections()) {
    // This is by itself an ineffective correction, because PSFs are normalized
    // to unity in the centre, so this scaling is lost. It is still useful
    // because by correcting this we get a PSF normalization factor that is more
    // sensible (see ~10 lines below this), and this may be displayed to the
    // user. It's also used to scale the normal images in the same way.
    //
    // Nevertheless, for the PSF we do not correct polarization leakage, because
    // we only make a Stokes I beam, hence we cannot do a full Mueller matrix
    // correction as we do for facets.
    //
    // One could imagine scenarios where the I and the Q,U,V PSFs are different.
    // For example when most of the time either the X dipole or the Y dipole is
    // active, and only a fraction of the time both dipoles are active. Then
    // Stokes I still has good uv-coverage, while Q,U,V have poor uv-coverage.
    // In practice that won't happen. The final deconvolution result is not
    // sensitive to small errors in the PSF anyway.
    const double factor = channel_info.averageDdPsfCorrection[psf.facet_index].GetStokesIValue();
    image *= 1.0 / std::sqrt(factor);
  }

  double normalize_factor;
  if (image[central_index] != 0.0)
    normalize_factor = 1.0 / image[central_index];
  else
    normalize_factor = 0.0;

  image *= normalize_factor * psf.spectral_index_correction;
  aocommon::Logger::Debug << "Normalized PSF by factor of " + ToString(normalize_factor) + ".\n";

  image.RemoveNans();
  const double min_pixel_scale =
      std::min(local_settings.pixel_scale_x, local_settings.pixel_scale_y);
  const double initial_fit_size = std::max(channel_info.beamSizeEstimate, min_pixel_scale);
  double beam_major, beam_minor, beam_pa, theoretic_beam_size;
  math::DetermineBeamSize(local_settings, beam_major, beam_minor, beam_pa, theoretic_beam_size,
                          image, initial_fit_size);
  // Create a temporary copy of the output channel info
  // and put the fitting and normalization result in the copy
  OutputChannelInfo local_channel_info(channel_info);
  local_channel_info.theoreticBeamSize = theoretic_beam_size;
  local_channel_info.beamMaj = beam_major;
  local_channel_info.beamMin = beam_minor;
  local_channel_info.beamPA = beam_pa;
  local_channel_info.psfNormalizationFactor = normalize_factor;

  // If this entry is the main psf, or if it is the dd-psf at the centre
  // then use the fitting result for the main image
  const bool is_central =
      !psf.is_dd_psf || psf.facet->Contains(schaapcommon::facets::PixelPosition(
                            settings.trimmed_image_width / 2, settings.trimmed_image_height / 2));
  if (is_central) {
    channel_info = local_channel_info;
    channel_info.centralPsfIndex = psf.facet_index;
  }

  const std::string name =
      (psf.is_dd_psf
           ? ImageFilename::GetPSFPrefix(local_settings, psf.channel_index, psf.interval_index,
                                         psf.facet_index)
           : ImageFilename::GetPSFPrefix(local_settings, psf.channel_index, psf.interval_index)) +
      "-psf.fits";
  aocommon::Logger::Info << "Writing PSF image " + name + "...\n";
  if (settings.is_uv_image_saved) {
    // Use the beam fit of this PSF, not that of the central PSF, so that the
    // headers of a direction-dependent PSF's uv files describe that PSF.
    WSCFitsWriter uv_writer = create_writer(local_channel_info);
    SaveUvImage(image, local_channel_info.normalizationFactor, "uvpsf", uv_writer);
  }

  WSCFitsWriter fits_writer = create_writer(local_channel_info);
  if (psf.is_dd_psf) {
    fits_writer.WriteFullNameImage(name, image, *psf.facet);
  } else {
    fits_writer.WriteFullNameImage(name, image);
  }
  return is_central;
}

bool ProcessFullPsf(const Settings& settings, const ImagingTableEntry& entry,
                    const WSCFitsWriterFactory& writer_factory, aocommon::Image& image,
                    OutputChannelInfo& channel_info) {
  FullPsfInfo psf;
  psf.facet_index = entry.facetIndex;
  psf.facet = entry.facet.get();
  psf.is_dd_psf = entry.isDdPsf;
  psf.spectral_index_correction = entry.siCorrection;
  psf.channel_index = entry.outputChannelIndex;
  psf.interval_index = entry.outputIntervalIndex;
  const auto create_writer = [&](const OutputChannelInfo& info) {
    return writer_factory.Create(entry, entry.polarization, info, false, false);
  };
  return ProcessFullPsf(settings, psf, create_writer, image, channel_info);
}

}  // namespace wsclean
