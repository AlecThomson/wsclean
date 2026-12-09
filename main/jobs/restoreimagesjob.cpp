#include "restoreimagesjob.h"

#include <cassert>
#include <cmath>

#include <aocommon/image.h>
#include <aocommon/logger.h>
#include <aocommon/units/angle.h>

#include <schaapcommon/math/restoreimage.h>

#include "../../idg/idgmsgridder.h"
#include "../../io/cachedimageset.h"
#include "../../io/imagefilename.h"
#include "../../io/psfprocessing.h"
#include "../../structures/primarybeam.h"
#include "../settings.h"

using aocommon::Image;
using aocommon::Logger;
using aocommon::PolarizationEnum;
using aocommon::units::Angle;

namespace wsclean {

std::unique_ptr<JobResult> RestoreImagesJob::Run(JobContext& context) {
  for (const ImagingTable::Group& group : facet_groups_) {
    RestoreGroup(context.settings, group);
  }
  return std::make_unique<EmptyJobResult>();
}

void RestoreImagesJob::RestoreGroup(const Settings& settings, const ImagingTable::Group& group) {
  const ImagingTableEntry& table_entry = *group.front();
  assert(table_entry.facetIndex == 0);

  // Restore model to residual and save image
  const size_t channel_index = table_entry.outputChannelIndex;
  const OutputChannelInfo& channel_info = (*info_per_channel_)[channel_index];

  const PolarizationEnum polarization = table_entry.polarization;
  for (size_t image_index = 0; image_index != table_entry.imageCount; ++image_index) {
    const bool is_imaginary = (image_index == 1);
    WSCFitsWriter writer(writer_factory_.Create(table_entry, is_imaginary, false));
    Image restored_image(settings.trimmed_image_width, settings.trimmed_image_height);
    residual_images_->Load(restored_image.Data(), polarization, channel_index, is_imaginary);

    if (settings.deconvolution_iteration_count != 0)
      writer.WriteImage("residual.fits", restored_image);

    if (settings.is_uv_image_saved) {
      WSCFitsWriter uv_writer(writer_factory_.Create(table_entry, is_imaginary, false));
      SaveUvImage(restored_image, channel_info.normalizationFactor, "uv", uv_writer);
    }

    Image model_image(settings.trimmed_image_width, settings.trimmed_image_height);
    model_images_->Load(model_image.Data(), polarization, channel_index, is_imaginary);
    double beam_maj = channel_info.beamMaj;
    double beam_min;
    double beam_pa;
    std::string beam_str;
    if (std::isfinite(beam_maj)) {
      beam_min = channel_info.beamMin;
      beam_pa = channel_info.beamPA;
      beam_str = "(beam=" + Angle::ToNiceString(beam_min) + "-" + Angle::ToNiceString(beam_maj) +
                 ", PA=" + Angle::ToNiceString(beam_pa) + ")";
    } else {
      beam_str = "(beam is neither fitted nor estimated -- using delta scales!)";
      beam_maj = 0.0;
      beam_min = 0.0;
      beam_pa = 0.0;
    }
    Logger::Info << "Rendering sources to restored image " + beam_str + "... ";
    Logger::Info.Flush();
    schaapcommon::math::RestoreImage(restored_image.Data(), model_image.Data(),
                                     settings.trimmed_image_width, settings.trimmed_image_height,
                                     beam_maj, beam_min, beam_pa, settings.pixel_scale_x,
                                     settings.pixel_scale_y);
    Logger::Info << "DONE\n";
    model_image.Reset();

    Logger::Info << "Writing restored image... ";
    Logger::Info.Flush();
    writer.WriteImage("image.fits", restored_image);
    Logger::Info << "DONE\n";
    restored_image.Reset();

    const bool has_facet_solutions = !settings.facet_solution_files.empty();
    ImageFilename image_name(channel_index, table_entry.outputIntervalIndex);

    // Checking for the _last_ polarization ensures that all images are
    // available before applying the primarybeam
    if (polarization == *settings.polarizations.rbegin()) {
      if (settings.GriddingUsesATerms()) {
        IdgMsGridder::SavePBCorrectedImages(writer.Writer(), image_name, "image", settings);
        if (settings.save_psf_pb)
          IdgMsGridder::SavePBCorrectedImages(writer.Writer(), image_name, "psf", settings);
        if (settings.deconvolution_iteration_count != 0) {
          IdgMsGridder::SavePBCorrectedImages(writer.Writer(), image_name, "residual", settings);
          IdgMsGridder::SavePBCorrectedImages(writer.Writer(), image_name, "model", settings);
        }
      } else if (settings.apply_primary_beam || settings.apply_facet_beam || has_facet_solutions) {
        if (has_facet_solutions)
          primary_beam_->CorrectBeamForFacetGain(image_name, group, channel_info);
        primary_beam_->CorrectImages(writer.Writer(), image_name, "image");
        if (settings.save_psf_pb) primary_beam_->CorrectImages(writer.Writer(), image_name, "psf");
        if (settings.deconvolution_iteration_count != 0) {
          primary_beam_->CorrectImages(writer.Writer(), image_name, "residual");
          primary_beam_->CorrectImages(writer.Writer(), image_name, "model");
        }
      }
    }
  }
}

}  // namespace wsclean
