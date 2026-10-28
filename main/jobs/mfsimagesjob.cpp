#include "mfsimagesjob.h"

#include <optional>
#include <string>

#include <aocommon/logger.h>
#include <aocommon/polarization.h>

#include "../../io/imagefilename.h"
#include "../../math/imageoperations.h"
#include "../settings.h"

using aocommon::Logger;
using aocommon::Polarization;
using aocommon::PolarizationEnum;

namespace wsclean {

std::unique_ptr<JobResult> MfsImagesJob::Run(JobContext& context) {
  const Settings& settings = context.settings;
  for (PolarizationEnum pol : settings.polarizations) {
    bool psf_was_made =
        (settings.deconvolutionIterationCount > 0 || settings.makePSF || settings.makePSFOnly) &&
        pol == *settings.polarizations.begin();

    if (psf_was_made) {
      const size_t n_directions = dd_psf_count_ ? dd_psf_count_ : 1;
      Logger::Debug << "Using PSF index " << info_for_mfs_.centralPsfIndex
                    << " for MF restoring beam fitting.\n";
      for (size_t direction = 0; direction != n_directions; ++direction) {
        std::optional<size_t> dd_psf_dir =
            dd_psf_count_ ? std::optional<size_t>(direction) : std::nullopt;
        OutputChannelInfo mfs_info = info_for_mfs_;
        math::MakeMFSImage(settings, *info_per_channel_, mfs_info, "psf", interval_index_, pol,
                           ImageFilenameType::Psf, dd_psf_dir);
        if (settings.savePsfPb)
          math::MakeMFSImage(settings, *info_per_channel_, mfs_info, "psf-pb", interval_index_, pol,
                             ImageFilenameType::Psf, dd_psf_dir);
        if (direction == info_for_mfs_.centralPsfIndex || dd_psf_count_ == 0) {
          info_for_mfs_ = mfs_info;
        }
      }
    }
    if (settings.GriddingUsesATerms()) {
      math::MakeMFSImage(settings, *info_per_channel_, info_for_mfs_, "", interval_index_, pol,
                         ImageFilenameType::Beam);
      // When faceting without beam, no beam images are stored, so skip
      // making the MFS beams in this case. In all other cases with beam, do
      // make them:
    } else if (settings.UsesBeam() &&
               (settings.facetSolutionFiles.empty() || settings.applyFacetBeam)) {
      // The (complex valued but Hermitian) Mueller matrices are stored with
      // 16 elements:
      constexpr size_t n_matrix_elements = 16;
      for (size_t beam_index = 0; beam_index != n_matrix_elements; ++beam_index) {
        math::MakeMFSImage(settings, *info_per_channel_, info_for_mfs_, std::to_string(beam_index),
                           interval_index_, pol, ImageFilenameType::Beam);
      }
    }

    if (!(pol == Polarization::YX && settings.polarizations.count(Polarization::XY) != 0) &&
        !settings.makePSFOnly) {
      if (settings.isDirtySaved)
        math::MakeMFSImage(settings, *info_per_channel_, info_for_mfs_, "dirty", interval_index_,
                           pol, ImageFilenameType::Normal);
      if (settings.deconvolutionIterationCount == 0) {
        math::MakeMFSImage(settings, *info_per_channel_, info_for_mfs_, "image", interval_index_,
                           pol, ImageFilenameType::Normal);
        if (settings.UsesBeam())
          math::MakeMFSImage(settings, *info_per_channel_, info_for_mfs_, "image-pb",
                             interval_index_, pol, ImageFilenameType::Normal);
      } else {
        math::MakeMFSImage(settings, *info_per_channel_, info_for_mfs_, "residual", interval_index_,
                           pol, ImageFilenameType::Normal);
        math::MakeMFSImage(settings, *info_per_channel_, info_for_mfs_, "model", interval_index_,
                           pol, ImageFilenameType::Normal);
        math::RenderMFSImage(settings, info_for_mfs_, interval_index_, pol, false, false);
        if (settings.UsesBeam()) {
          math::MakeMFSImage(settings, *info_per_channel_, info_for_mfs_, "residual-pb",
                             interval_index_, pol, ImageFilenameType::Normal);
          math::MakeMFSImage(settings, *info_per_channel_, info_for_mfs_, "model-pb",
                             interval_index_, pol, ImageFilenameType::Normal);
          math::RenderMFSImage(settings, info_for_mfs_, interval_index_, pol, false, true);
        }
      }
      if (Polarization::IsComplex(pol)) {
        if (settings.isDirtySaved)
          math::MakeMFSImage(settings, *info_per_channel_, info_for_mfs_, "dirty", interval_index_,
                             pol, ImageFilenameType::Imaginary);
        if (settings.deconvolutionIterationCount == 0) {
          math::MakeMFSImage(settings, *info_per_channel_, info_for_mfs_, "image", interval_index_,
                             pol, ImageFilenameType::Imaginary);
          if (settings.UsesBeam())
            math::MakeMFSImage(settings, *info_per_channel_, info_for_mfs_, "image-pb",
                               interval_index_, pol, ImageFilenameType::Imaginary);
        } else {
          math::MakeMFSImage(settings, *info_per_channel_, info_for_mfs_, "residual",
                             interval_index_, pol, ImageFilenameType::Imaginary);
          math::MakeMFSImage(settings, *info_per_channel_, info_for_mfs_, "model", interval_index_,
                             pol, ImageFilenameType::Imaginary);
          math::RenderMFSImage(settings, info_for_mfs_, interval_index_, pol, true, false);
          if (settings.UsesBeam()) {
            math::MakeMFSImage(settings, *info_per_channel_, info_for_mfs_, "residual-pb",
                               interval_index_, pol, ImageFilenameType::Imaginary);
            math::MakeMFSImage(settings, *info_per_channel_, info_for_mfs_, "model-pb",
                               interval_index_, pol, ImageFilenameType::Imaginary);
            math::RenderMFSImage(settings, info_for_mfs_, interval_index_, pol, true, true);
          }
        }
      }
    }
  }

  auto result = std::make_unique<Result>();
  result->info_for_mfs = std::move(info_for_mfs_);
  return result;
}

}  // namespace wsclean
