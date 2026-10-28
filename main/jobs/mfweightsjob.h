#ifndef MAIN_JOBS_MF_WEIGHTS_JOB_H_
#define MAIN_JOBS_MF_WEIGHTS_JOB_H_

#include <memory>
#include <string>

#include "../../io/imageweightcache.h"
#include "../../scheduling/localjob.h"
#include "../../structures/imagingtable.h"
#include "../mshelper.h"

namespace wsclean {

/**
 * Calculates the multi-frequency imaging weights (-mf-weighting) of all
 * entries of an imaging table and stores them in the weight cache.
 */
class MfWeightsJob final : public LocalJob {
 public:
  using Result = EmptyJobResult;

  MfWeightsJob(const ImagingTable& imaging_table, ImageWeightCache& cache, MsHelper& ms_helper)
      : imaging_table_(&imaging_table), cache_(&cache), ms_helper_(&ms_helper) {}

  std::unique_ptr<JobResult> Run(JobContext& context) override;

  std::string Description() const override { return "mf weighting job"; }

 private:
  const ImagingTable* imaging_table_;
  ImageWeightCache* cache_;
  MsHelper* ms_helper_;
};

}  // namespace wsclean

#endif
