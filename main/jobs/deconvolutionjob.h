#ifndef MAIN_JOBS_DECONVOLUTION_JOB_H_
#define MAIN_JOBS_DECONVOLUTION_JOB_H_

#include <cstddef>
#include <memory>
#include <string>

#include <radler/radler.h>

#include "../../scheduling/localjob.h"

namespace wsclean {

/**
 * Runs the minor iterations of one major iteration: deconvolves the residual
 * images and adds the found components to the model images.
 */
class DeconvolutionJob final : public LocalJob {
 public:
  struct Result final : public LocalJobResult {
    // True if another major iteration should be run, see
    // radler::Radler::Perform().
    bool another_iteration_required = false;
  };

  /** @param major_iteration_number 1-based number of the major iteration. */
  DeconvolutionJob(radler::Radler& radler, size_t major_iteration_number)
      : radler_(&radler), major_iteration_number_(major_iteration_number) {}

  std::unique_ptr<JobResult> Run(JobContext& context) override;

  std::string Description() const override { return "deconvolution job"; }

 private:
  radler::Radler* radler_;
  size_t major_iteration_number_;
};

}  // namespace wsclean

#endif
