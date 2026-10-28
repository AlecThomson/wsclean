#include "reorderjob.h"

#include "../mshelper.h"
#include "../settings.h"

namespace wsclean {

namespace {
// In-memory data is only supported when imaging.
bool UsesInMemoryData(const Settings& settings, bool is_predict_mode) {
  return settings.inMemoryData && !is_predict_mode;
}
}  // namespace

bool ReorderJob::IsNeeded(const Settings& settings, bool is_predict_mode) {
  return settings.reuseReorder || UsesInMemoryData(settings, is_predict_mode) || settings.doReorder;
}

std::unique_ptr<JobResult> ReorderJob::Run(JobContext& context) {
  const Settings& settings = context.settings;
  if (settings.reuseReorder) {
    ms_helper_->ReuseReorderedFiles(*imaging_table_);
  } else if (UsesInMemoryData(settings, is_predict_mode_)) {
    ms_helper_->PrepareInMemoryData(*imaging_table_, is_predict_mode_);
  } else if (settings.doReorder) {
    ms_helper_->PerformReordering(*imaging_table_, is_predict_mode_);
  }
  return std::make_unique<EmptyJobResult>();
}

}  // namespace wsclean
