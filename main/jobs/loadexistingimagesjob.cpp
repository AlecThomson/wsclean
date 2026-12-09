#include "loadexistingimagesjob.h"

#include <stdexcept>

#include <aocommon/fits/fitsreader.h>
#include <aocommon/image.h>
#include <aocommon/logger.h>

#include "../../io/cachedimageset.h"
#include "../../io/imagefilename.h"
#include "../../io/psfprocessing.h"
#include "../../structures/imagingtableentry.h"
#include "../settings.h"

using aocommon::Logger;

namespace wsclean {

std::unique_ptr<JobResult> LoadExistingImagesJob::Run(JobContext& context) {
  const Settings& settings = context.settings;
  const bool is_psf = kind_ == Kind::kPsf;
  const aocommon::PolarizationEnum first_polarization = *settings.polarizations.begin();
  auto result = std::make_unique<Result>();

  for (ImagingTableEntry* entry : entries_) {
    if (is_psf)
      Logger::Info << "Loading existing PSF from disk...\n";
    else
      Logger::Info << "Loading existing dirty image from disk...\n";

    std::string name;
    Settings modified_settings(settings);
    if (is_psf) {
      modified_settings.prefix_name = settings.reuse_psf_prefix;
      name = ImageFilename::GetPSFPrefix(modified_settings, entry->outputChannelIndex,
                                         entry->outputIntervalIndex) +
             "-psf.fits";
    } else {
      modified_settings.prefix_name = settings.reuse_dirty_prefix;
      name =
          ImageFilename::GetPrefix(modified_settings, entry->polarization,
                                   entry->outputChannelIndex, entry->outputIntervalIndex, false) +
          "-dirty.fits";
    }
    aocommon::FitsReader reader(name);
    if (reader.ImageWidth() != settings.trimmed_image_width ||
        reader.ImageHeight() != settings.trimmed_image_height)
      throw std::runtime_error(
          "Image width and height of reused PSF don't match with given settings");
    aocommon::Image image(reader.ImageWidth(), reader.ImageHeight());
    reader.Read(image.Data());

    const size_t channel_index = entry->outputChannelIndex;
    OutputChannelInfo& channel_info = (*info_per_channel_)[channel_index];

    entry->imageWeight = reader.ReadDoubleKey("WSCIMGWG");
    channel_info.weight = entry->imageWeight;
    reader.ReadDoubleKeyIfExists("WSCVWSUM", channel_info.visibilityWeightSum);
    double n_visibilities = channel_info.visibilityCount;
    reader.ReadDoubleKeyIfExists("WSCNVIS", n_visibilities);
    channel_info.visibilityCount = static_cast<size_t>(n_visibilities);
    reader.ReadDoubleKeyIfExists("WSCENVIS", channel_info.effectiveVisibilityCount);
    reader.ReadDoubleKeyIfExists("WSCNORMF", channel_info.normalizationFactor);
    entry->normalizationFactor = channel_info.normalizationFactor;

    if (is_psf) {
      if (ProcessFullPsf(settings, *entry, writer_factory_, image, channel_info)) {
        result->central_psf_index = entry->facetIndex;
      }
      image_cache_->SetWSCFitsWriter(writer_factory_.Create(*entry, false, false));
      image_cache_->Store(image.Data(), first_polarization, channel_index, false);
    } else {
      image_cache_->SetWSCFitsWriter(
          writer_factory_.Create(*entry, first_polarization, false, false));
      for (size_t image_index = 0; image_index != entry->imageCount; ++image_index) {
        const bool is_imaginary = (image_index == 1);
        WSCFitsWriter writer(
            writer_factory_.Create(*entry, first_polarization, is_imaginary, false));
        image_cache_->Store(image, first_polarization, channel_index, is_imaginary);
        if (settings.is_dirty_saved) {
          Logger::Info << "Writing dirty image...\n";
          writer.WriteImage("dirty.fits", image);
        }
      }
    }
  }
  return result;
}

}  // namespace wsclean
