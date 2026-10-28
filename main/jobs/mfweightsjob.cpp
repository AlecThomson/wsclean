#include "mfweightsjob.h"

#include "../imageweightinitializer.h"

namespace wsclean {

std::unique_ptr<JobResult> MfWeightsJob::Run(JobContext& context) {
  InitializeMfWeights(context.settings, *imaging_table_, *cache_, *ms_helper_);
  return std::make_unique<EmptyJobResult>();
}

}  // namespace wsclean
