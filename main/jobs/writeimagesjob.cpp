#include "writeimagesjob.h"

#include <aocommon/image.h>
#include <aocommon/logger.h>

#include "../../io/cachedimageset.h"
#include "../../structures/imagingtableentry.h"
#include "../settings.h"

using aocommon::Logger;
using aocommon::Polarization;

namespace wsclean {

std::string WriteImagesJob::Description() const {
  switch (kind_) {
    case Kind::kIterationResidual:
      return "write iteration residual";
    case Kind::kModel:
      return "write model";
  }
  return "write images";
}

std::unique_ptr<JobResult> WriteImagesJob::Run(JobContext& context) {
  const Settings& settings = context.settings;
  const bool is_model = kind_ == Kind::kModel;
  const std::string suffix =
      is_model ? "model.fits" : "iter" + std::to_string(iteration_) + "-residual.fits";
  Logger::Info << (is_model ? "Writing model image...\n"
                            : "Writing iteration residual image(s)...\n");

  aocommon::Image image(settings.trimmed_image_width, settings.trimmed_image_height);
  for (const ImagingTableEntry* entry : entries_) {
    const size_t channel_index = entry->outputChannelIndex;
    // YX is never stored: it is the imaginary part of XY.
    if (entry->polarization == Polarization::YX) {
      cache_->Load(image.Data(), Polarization::XY, channel_index, true);
      WSCFitsWriter writer(writer_factory_.Create(*entry, Polarization::XY, true, is_model));
      writer.WriteImage(suffix, image);
    } else {
      cache_->Load(image.Data(), entry->polarization, channel_index, false);
      WSCFitsWriter writer(writer_factory_.Create(*entry, entry->polarization, false, is_model));
      writer.WriteImage(suffix, image);
    }
  }
  return std::make_unique<EmptyJobResult>();
}

}  // namespace wsclean
