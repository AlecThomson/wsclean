#include "reorderjob.h"

#include "../mshelper.h"
#include "../settings.h"

namespace wsclean {

namespace {
// In-memory data is only supported when imaging.
bool UsesInMemoryData(const Settings& settings, bool is_predict_mode) {
  return settings.in_memory_data && !is_predict_mode;
}
}  // namespace

bool ReorderJob::IsNeeded(const Settings& settings, bool is_predict_mode) {
  return settings.reuse_reorder || UsesInMemoryData(settings, is_predict_mode) ||
         settings.do_reorder;
}

std::unique_ptr<JobResult> ReorderJob::Run(JobContext& context) {
  const Settings& settings = context.settings;
  if (settings.reuse_reorder) {
    ms_helper_->ReuseReorderedFiles(*imaging_table_);
  } else if (UsesInMemoryData(settings, is_predict_mode_)) {
    ms_helper_->PrepareInMemoryData(*imaging_table_, is_predict_mode_);
  } else if (settings.do_reorder) {
    ms_helper_->PerformReordering(*imaging_table_, is_predict_mode_);
  }
  return std::make_unique<EmptyJobResult>();
}

}  // namespace wsclean
