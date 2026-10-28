#ifndef MAIN_JOBS_RESET_MODEL_COLUMNS_JOB_H_
#define MAIN_JOBS_RESET_MODEL_COLUMNS_JOB_H_

#include <memory>
#include <string>

#include "../../scheduling/localjob.h"
#include "../../structures/imagingtable.h"
#include "../mshelper.h"

namespace wsclean {

/**
 * Sets the model data of the measurement sets to zero. This is required
 * before predicting facets, because the prediction of each facet is added to
 * the model data.
 */
class ResetModelColumnsJob final : public LocalJob {
 public:
  using Result = EmptyJobResult;

  // Resets the model data of the first entry of each facet group.
  ResetModelColumnsJob(MsHelper& ms_helper, ImagingTable::Groups facet_groups)
      : ms_helper_(&ms_helper), facet_groups_(std::move(facet_groups)) {}

  std::unique_ptr<JobResult> Run(JobContext& context) override;

  std::string Description() const override { return "reset model columns job"; }

 private:
  MsHelper* ms_helper_;
  ImagingTable::Groups facet_groups_;
};

/**
 * Resets the model data that the given entry is predicted into. Does the work
 * of a ResetModelColumnsJob for a single entry.
 */
void ResetModelColumns(MsHelper& ms_helper, const ImagingTableEntry& entry);

}  // namespace wsclean

#endif
