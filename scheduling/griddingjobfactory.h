#ifndef SCHEDULING_GRIDDING_JOB_FACTORY_H_
#define SCHEDULING_GRIDDING_JOB_FACTORY_H_

#include <memory>
#include <vector>

#include <aocommon/image.h>
#include <aocommon/multibanddata.h>
#include <aocommon/polarization.h>

#include "../main/imageweightinitializer.h"
#include "../main/mshelper.h"
#include "../structures/imagingtableentry.h"
#include "../structures/observationinfo.h"

#include "griddingjob.h"
#include "metadatacache.h"

namespace wsclean {

class GriddingJobFactory {
 public:
  explicit GriddingJobFactory(MsHelper& ms_helper, const Settings& settings,
                              const ObservationInfo& observation_info, double l_shift,
                              double m_shift, size_t imaging_table_size,
                              const std::vector<OutputChannelInfo>* info_per_channel)
      : ms_helper_(ms_helper),
        settings_{settings},
        observation_info_{observation_info},
        l_shift_{l_shift},
        m_shift_{m_shift},
        metadata_cache_{imaging_table_size},
        info_per_channel_(info_per_channel) {}

  /**
   * Creates gridding / inversion jobs for PSF images.
   * @param facet_group Group with all imaging table entries (facets) for a
   * single PSF image.
   * When faceting is disabled, the group contains only one entry.
   * @param combine_facets True: Create a single job for all facets.
   * False: Create an individual job for each facet.
   */
  std::vector<GriddingJob> CreatePsfJobs(const ImagingTable::Group& facet_group,
                                         ImageWeightCache& image_weight_cache, bool combine_facets,
                                         bool is_first_job, size_t major_iteration);

  /**
   * Creates gridding / inversion jobs.
   * @param facet_group Group with all imaging table entries (facets) for a
   * single PSF image.
   * When faceting is disabled, the group contains only one entry.
   * @param is_first_job True for the first gridding job. WSClean produces
   * more verbose logging output for the first job.
   * @param is_first_inversion True if the job is part of the first set of
   * gridding / inversion jobs.
   * @param combine_facets True: Create a single job for all facets.
   * False: Create an individual job for each facet.
   */
  std::vector<GriddingJob> CreateInvertJobs(
      const ImagingTable::Group& facet_group, ImageWeightCache& image_weight_cache,
      bool combine_facets, bool is_first_job, bool is_first_inversion,
      std::vector<std::unique_ptr<AverageBeam>>&& average_beams, size_t major_iteration,
      bool update_beam_info);

  /**
   * Creates a degridding / predict job.
   */
  std::vector<GriddingJob> CreatePredictJobs(
      const ImagingTable::Group& facet_group, ImageWeightCache& image_weight_cache,
      bool combine_facets, std::vector<std::vector<aocommon::Image>>&& model_images,
      std::vector<std::unique_ptr<AverageBeam>>&& average_beams, size_t major_iteration);

  const std::vector<std::unique_ptr<MetaDataCache>>& GetMetaDataCache() const {
    return metadata_cache_;
  }

  void SetMetaDataCacheEntry(const ImagingTableEntry& entry, std::unique_ptr<MetaDataCache> cache) {
    assert(entry.index < metadata_cache_.size());
    metadata_cache_[entry.index] = std::move(cache);
  }

 private:
  /// Add a facet structure to the last created job.
  /// @param jobs The current list of created jobs.
  /// @param entry ImagingTableEntry with facet-specific data.
  /// @param average_beam Average beam value for the facet. May be empty.
  /// @param model_images Model images (for predict jobs only).
  void AddFacet(std::vector<GriddingJob>& jobs, const ImagingTableEntry& entry,
                std::unique_ptr<AverageBeam> average_beam = nullptr,
                std::vector<aocommon::Image>&& model_images = {});

  /// Determine the polarization value for an invert or predict job.
  aocommon::PolarizationEnum DeterminePolarization(const ImagingTableEntry& entry) const;

  /// Common code for initializing a job.
  /// After this function, the remaining job fields should be initialized.
  GriddingJob CreateBase(const ImagingTableEntry& entry, ImageWeightCache& image_weight_cache,
                         bool is_first_job, size_t major_iteration);

 private:
  MsHelper& ms_helper_;
  const Settings& settings_;
  const ObservationInfo& observation_info_;
  const double l_shift_, m_shift_;
  std::vector<std::unique_ptr<MetaDataCache>> metadata_cache_;
  const std::vector<OutputChannelInfo>* info_per_channel_;
};

}  // namespace wsclean

#endif
