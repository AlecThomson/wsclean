#ifndef MAIN_JOBS_FACET_PARTITION_JOB_H_
#define MAIN_JOBS_FACET_PARTITION_JOB_H_

#include <memory>
#include <string>
#include <vector>

#include "../../io/cachedimageset.h"
#include "../../scheduling/localjob.h"
#include "../../structures/imagingtable.h"
#include "../../structures/outputchannelinfo.h"
#include "../settings.h"

namespace wsclean {

/**
 * Cuts the full-size model images into facet images, which are needed for
 * predicting the visibilities per facet.
 */
class FacetPartitionJob final : public LocalJob {
 public:
  using Result = EmptyJobResult;

  /**
   * @param facet_groups Each group holds the facets of one model image.
   * @param model_images Holds the full images, and receives the facet images.
   * @param info_per_channel Provides the facet corrections, which are undone
   * if facet corrections are used, see PartitionModelIntoFacets().
   */
  FacetPartitionJob(ImagingTable::Groups facet_groups, CachedImageSet& model_images,
                    const std::vector<OutputChannelInfo>& info_per_channel)
      : facet_groups_(std::move(facet_groups)),
        model_images_(&model_images),
        info_per_channel_(&info_per_channel) {}

  std::unique_ptr<JobResult> Run(JobContext& context) override;

  std::string Description() const override { return "facet partition job"; }

 private:
  ImagingTable::Groups facet_groups_;
  CachedImageSet* model_images_;
  const std::vector<OutputChannelInfo>* info_per_channel_;
};

/**
 * Does the work of a FacetPartitionJob. It is also called directly when only
 * predicting, where the model images are partitioned while the previous
 * channels are predicted.
 * @param info_per_channel Before deconvolution, images are converted to
 * 'flat noise' images by multiplying them with the square root of the average
 * squared facet correction. If not null and facet corrections are used, this
 * is undone, to convert the model images back to flat gain.
 */
void PartitionModelIntoFacets(const Settings& settings, const ImagingTable::Groups& facet_groups,
                              CachedImageSet& model_images,
                              const std::vector<OutputChannelInfo>* info_per_channel);

}  // namespace wsclean

#endif
