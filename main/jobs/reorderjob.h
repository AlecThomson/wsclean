#ifndef MAIN_JOBS_REORDER_JOB_H_
#define MAIN_JOBS_REORDER_JOB_H_

#include <memory>
#include <string>

#include "../../scheduling/localjob.h"
#include "../../structures/imagingtable.h"
#include "../mshelper.h"
#include "../settings.h"

namespace wsclean {

/**
 * Prepares the measurement set data for gridding: reorders it into temporary
 * files, reuses earlier reordered files or prepares in-memory data, depending
 * on the settings.
 */
class ReorderJob final : public LocalJob {
 public:
  using Result = EmptyJobResult;

  /** @param is_predict_mode True when only predicting (wsclean -predict). */
  ReorderJob(MsHelper& ms_helper, const ImagingTable& imaging_table, bool is_predict_mode)
      : ms_helper_(&ms_helper), imaging_table_(&imaging_table), is_predict_mode_(is_predict_mode) {}

  // False if the settings require no preparation of the data.
  static bool IsNeeded(const Settings& settings, bool is_predict_mode);

  std::unique_ptr<JobResult> Run(JobContext& context) override;

  std::string Description() const override { return "reorder job"; }

 private:
  MsHelper* ms_helper_;
  const ImagingTable* imaging_table_;
  bool is_predict_mode_;
};

}  // namespace wsclean

#endif
