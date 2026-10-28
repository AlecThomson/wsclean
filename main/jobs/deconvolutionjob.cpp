#include "deconvolutionjob.h"

#include <radler/radler.h>

namespace wsclean {

std::unique_ptr<JobResult> DeconvolutionJob::Run(JobContext& context) {
  auto result = std::make_unique<Result>();
  radler_->Perform(result->another_iteration_required, major_iteration_number_);
  return result;
}

}  // namespace wsclean
