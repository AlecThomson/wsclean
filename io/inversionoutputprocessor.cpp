#include "inversionoutputprocessor.h"

#include <algorithm>
#include <cassert>
#include <limits>
#include <utility>

#include <aocommon/logger.h>

#include <schaapcommon/facets/facet.h>

#include "psfprocessing.h"

using aocommon::Logger;

namespace wsclean {

bool InversionOutputProcessor::Process(InversionOutput& output, OutputChannelInfo& channel_info) {
  assert(job_.operation == GriddingJob::Invert);
  if (job_.image_psf) {
    return ProcessPsfs(output, channel_info);
  } else {
    ProcessImages(output, channel_info);
    return job_.update_beam_info;
  }
}

void InversionOutputProcessor::StoreAndCombineXYandYX(size_t facet_index,
                                                      const schaapcommon::facets::Facet* facet,
                                                      aocommon::Polarization polarization,
                                                      bool is_imaginary,
                                                      const aocommon::Image& image) {
  const size_t channel_index = job_.output_channel_index;
  if (polarization == aocommon::Polarization::YX &&
      settings_.polarizations.count(aocommon::Polarization::XY) != 0) {
    Logger::Info << "Adding XY and YX together...\n";
    aocommon::Image xy_image;
    if (facet) {
      // Trimmed facet size
      xy_image = aocommon::Image(facet->GetTrimmedBoundingBox().Width(),
                                 facet->GetTrimmedBoundingBox().Height());
    } else {
      // Full image size
      xy_image = aocommon::Image(settings_.trimmed_image_width, settings_.trimmed_image_height);
    }

    image_cache_.LoadFacet(xy_image.Data(), aocommon::Polarization::XY, channel_index, facet_index,
                           facet, is_imaginary);
    if (is_imaginary) {
      for (size_t i = 0; i != xy_image.Size(); ++i) xy_image[i] = (xy_image[i] - image[i]) * 0.5;
    } else {
      for (size_t i = 0; i != xy_image.Size(); ++i) xy_image[i] = (xy_image[i] + image[i]) * 0.5;
    }
    image_cache_.StoreFacet(xy_image, aocommon::Polarization::XY, channel_index, facet_index, facet,
                            is_imaginary);
  } else {
    image_cache_.StoreFacet(image, polarization, channel_index, facet_index, facet, is_imaginary);
  }
}

void InversionOutputProcessor::ProcessImages(InversionOutput& output,
                                             OutputChannelInfo& channel_info) {
  // If no PSF is made, also set the beam size. If the PSF was made, these
  // would already be set after imaging the PSF.
  if (job_.update_beam_info) {
    if (settings_.theoretic_beam) {
      channel_info.beamMaj = std::max(output.beam_size, settings_.gaussian_taper_beam_size);
      channel_info.beamMin = std::max(output.beam_size, settings_.gaussian_taper_beam_size);
      channel_info.beamPA = 0.0;
    } else if (settings_.manual_beam_major_size != 0.0) {
      channel_info.beamMaj = settings_.manual_beam_major_size;
      channel_info.beamMin = settings_.manual_beam_minor_size;
      channel_info.beamPA = settings_.manual_beam_pa;
    } else {
      channel_info.beamMaj = std::numeric_limits<double>::quiet_NaN();
      channel_info.beamMin = std::numeric_limits<double>::quiet_NaN();
      channel_info.beamPA = std::numeric_limits<double>::quiet_NaN();
    }
  }

  for (FacetInversionOutput& facet_output : output.facets) {
    const schaapcommon::facets::Facet* facet = facet_output.facet;
    const size_t facet_index = facet_output.facet_index;

    channel_info.weight = facet_output.image_weight;
    channel_info.normalizationFactor = facet_output.normalization_factor;
    if (!facet_output.average_correction.IsZero()) {
      channel_info.averageFacetCorrection[facet_index] = facet_output.average_correction;
      channel_info.averageFacetCorrectionWithSmearing[facet_index] =
          facet_output.average_correction_with_smearing;
      channel_info.averageBeamFacetCorrection[facet_index] = facet_output.average_beam_correction;
    }

    using PolImagesPair = std::pair<const aocommon::Polarization, std::vector<aocommon::Image>>;
    std::vector<PolImagesPair> image_list;
    if (settings_.gridder_type == GridderType::IDG && settings_.polarizations.size() != 1) {
      assert(facet_output.images.size() == settings_.polarizations.size());
      image_list.reserve(facet_output.images.size());
      auto pol_iter = settings_.polarizations.begin();
      for (size_t pol_index = 0; pol_index != facet_output.images.size(); ++pol_index, ++pol_iter)
        image_list.emplace_back(
            *pol_iter, std::vector<aocommon::Image>{std::move(facet_output.images[pol_index])});
    } else {
      image_list.emplace_back(job_.polarization, std::move(facet_output.images));
    }

    for (PolImagesPair& pol_image_pair : image_list) {
      std::vector<aocommon::Image>& images = pol_image_pair.second;
      const aocommon::Polarization polarization = pol_image_pair.first;
      for (size_t i = 0; i != images.size(); ++i) {
        // Gridders that apply a-terms normalize the dirty images, and so does
        // IDG without them.
        const bool is_normalized =
            settings_.gridder_type == GridderType::IDG || settings_.GriddingUsesATerms();
        const double psf_factor = is_normalized ? 1.0 : channel_info.psfNormalizationFactor;
        images[i] *= psf_factor * job_.spectral_index_correction;
        const bool is_imaginary = i == 1;
        StoreAndCombineXYandYX(facet_index, facet, polarization, is_imaginary, images[i]);
      }

      // Write the dirty image when not using facets. If facets are used,
      // stitchFacets() does this instead.
      if (job_.is_first_inversion && !facet && settings_.is_dirty_saved) {
        for (size_t image_index = 0; image_index != job_.image_count; ++image_index) {
          const bool is_imaginary = (image_index == 1);
          WSCFitsWriter writer = CreateWriter(channel_info, polarization, is_imaginary);
          aocommon::Image dirty_image(settings_.trimmed_image_width,
                                      settings_.trimmed_image_height);
          image_cache_.Load(dirty_image.Data(), polarization, job_.output_channel_index,
                            is_imaginary);
          Logger::Info << "Writing dirty image...\n";
          writer.WriteImage("dirty.fits", dirty_image);
        }
      }
    }
  }
}

bool InversionOutputProcessor::ProcessPsfs(InversionOutput& output,
                                           OutputChannelInfo& channel_info) {
  bool has_beam_fit = false;

  channel_info.beamSizeEstimate = output.beam_size;
  channel_info.visibilityCount = output.gridded_visibility_count;
  channel_info.visibilityWeightSum = output.visibility_weight_sum;

  for (FacetInversionOutput& facet_output : output.facets) {
    const schaapcommon::facets::Facet* facet = facet_output.facet;
    const size_t facet_index = facet_output.facet_index;
    aocommon::Image& psf_image = facet_output.images.front();

    channel_info.weight = facet_output.image_weight;
    channel_info.normalizationFactor = facet_output.normalization_factor;
    channel_info.wGridSize = facet_output.w_grid_size;
    channel_info.effectiveVisibilityCount = facet_output.effective_visibility_count;

    if (output.is_dd_psf) {
      channel_info.averageDdPsfCorrection[facet_index] = facet_output.average_correction;
    } else {
      channel_info.averageFacetCorrection[facet_index] = facet_output.average_correction;
      channel_info.averageFacetCorrectionWithSmearing[facet_index] =
          facet_output.average_correction_with_smearing;
      channel_info.averageBeamFacetCorrection[facet_index] = facet_output.average_beam_correction;
    }

    // A PSF that is not split in facets is processed here. PSFs that are made
    // per facet are stitched by WSClean, which then processes the full PSF.
    if (output.is_dd_psf || !facet) {
      FullPsfInfo psf;
      psf.facet_index = facet_index;
      psf.facet = facet;
      psf.is_dd_psf = output.is_dd_psf;
      psf.spectral_index_correction = job_.spectral_index_correction;
      psf.channel_index = job_.output_channel_index;
      psf.interval_index = job_.output_interval_index;
      const auto create_writer = [&](const OutputChannelInfo& info) {
        return CreateWriter(info, job_.polarization, false);
      };
      const bool is_fit_stored =
          ProcessFullPsf(settings_, psf, create_writer, psf_image, channel_info);
      has_beam_fit = has_beam_fit || is_fit_stored;
    }

    // Store the PSF in memory (single image mode) or on the (shared) file
    // system. A separate writer is used, so that the writer of the shared
    // cache is never modified concurrently.
    WSCFitsWriter psf_writer = CreateWriter(channel_info, job_.polarization, false);
    image_cache_.StoreFacet(psf_image, psf_writer, *settings_.polarizations.begin(),
                            job_.output_channel_index, facet_index, facet, false);
  }
  return has_beam_fit;
}

}  // namespace wsclean
