#include "facetpartitionjob.h"

#include <cmath>

#include <aocommon/image.h>
#include <aocommon/logger.h>

#include <schaapcommon/facets/facetimage.h>

#include "../../io/cachedimageset.h"
#include "../../structures/outputchannelinfo.h"
#include "../settings.h"

namespace wsclean {

namespace {
void PartitionSingleGroup(const Settings& settings, const ImagingTable::Group& facet_group,
                          size_t image_index, CachedImageSet& image_cache,
                          const aocommon::Image& full_image,
                          schaapcommon::facets::FacetImage& facet_image,
                          const std::vector<OutputChannelInfo>* info_per_channel) {
  const bool is_imaginary = (image_index == 1);
  for (const std::shared_ptr<ImagingTableEntry>& facet_entry : facet_group) {
    const size_t channel_index = facet_entry->outputChannelIndex;
    facet_image.SetFacet(*facet_entry->facet, true);
    facet_image.CopyToFacet({full_image.Data()});
    if (info_per_channel && settings.UseFacetCorrections()) {
      // Before deconvolution, the images are converted to a 'flat noise' image using the square
      // root of the average squared gain correction. Undo that scaling here to convert the model
      // back to flat gain.
      const OutputChannelInfo& channel_info = (*info_per_channel)[channel_index];
      double scaling_factor;
      if (settings.apply_time_frequency_smearing) {
        // The smearing corrections are (only) applied in the forward direction,
        // see VisibilityModifier::TotalCorrectionWithSmearingSum();
        const double correction_without_smearing =
            channel_info.averageFacetCorrection[facet_entry->facetIndex].GetStokesIValue();
        const double correction_with_smearing =
            channel_info.averageFacetCorrectionWithSmearing[facet_entry->facetIndex]
                .GetStokesIValue();
        // The dirty image response is linear in smearing whereas the other effects are squared.
        // Facet stitching converts it to flat noise using sqrt(correction_without_smearing). To go
        // to true flat gain, this factor is undone, and then the full correction_with_smearing
        // factor is used, giving:
        scaling_factor = correction_with_smearing / std::sqrt(correction_without_smearing);
      } else {
        scaling_factor = std::sqrt(
            channel_info.averageFacetCorrection[facet_entry->facetIndex].GetStokesIValue());
      }
      facet_image *= 1.0 / scaling_factor;
    }
    image_cache.StoreFacet(facet_image, facet_entry->polarization, channel_index,
                           facet_entry->facetIndex, is_imaginary);
  }
}
}  // namespace

void PartitionModelIntoFacets(const Settings& settings, const ImagingTable::Groups& facet_groups,
                              CachedImageSet& model_images,
                              const std::vector<OutputChannelInfo>* info_per_channel) {
  aocommon::Logger::Info << "Clipping model image into facets...\n";
  // Allocate full image
  aocommon::Image full_image(settings.trimmed_image_width, settings.trimmed_image_height);
  // Initialize FacetImage with properties of stitched image, always
  // stitch facets for 1 spectral term.
  schaapcommon::facets::FacetImage facet_image(settings.trimmed_image_width,
                                               settings.trimmed_image_height, 1);
  for (const ImagingTable::Group& facet_group : facet_groups) {
    const size_t image_count = facet_group.front()->imageCount;
    model_images.Load(full_image.Data(), facet_group.front()->polarization,
                      facet_group.front()->outputChannelIndex, false);
    for (size_t image_index = 0; image_index != image_count; ++image_index) {
      PartitionSingleGroup(settings, facet_group, image_index, model_images, full_image,
                           facet_image, info_per_channel);
    }
  }
}

std::unique_ptr<JobResult> FacetPartitionJob::Run(JobContext& context) {
  PartitionModelIntoFacets(context.settings, facet_groups_, *model_images_, info_per_channel_);
  return std::make_unique<EmptyJobResult>();
}

}  // namespace wsclean
