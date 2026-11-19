#ifndef MAIN_JOBS_WEIGHT_GRIDDING_JOB_H_
#define MAIN_JOBS_WEIGHT_GRIDDING_JOB_H_

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "../../scheduling/job.h"
#include "../../structures/imageweights.h"
#include "../../structures/mslistitem.h"

namespace wsclean {

class WeightGriddingJobResult final : public JobResult {
 public:
  void Serialize(aocommon::SerialOStream& stream) const override;
  void Unserialize(aocommon::SerialIStream& stream) override;

  // The weight grid of this job's items. FinishGridding() is not called on it yet, because the
  // caller first adds up the results of all jobs.
  std::unique_ptr<ImageWeights> weights;
};

/**
 * Grids the weights of measurement set items into one new weight grid, see ImageWeights::Grid().
 * The caller adds up the grids of all jobs, see ImageWeights::Add().
 *
 * It holds copies of everything it needs, so that it can be sent to the node that handles its
 * channels. With node local reordered data, that is the only node that has the data.
 */
class WeightGriddingJob final : public DistributableJob {
 public:
  using Result = WeightGriddingJobResult;

  WeightGriddingJob() = default;
  WeightGriddingJob(JobDistribution distribution, std::vector<MsListItem> ms_items,
                    const ImageWeightsLayout& layout)
      : DistributableJob(distribution), ms_items_(std::move(ms_items)), layout_(layout) {}

  std::unique_ptr<JobResult> Run(JobContext& context) override;

  /**
   * Grids the items in parallel and returns their weight grid.
   *
   * - It uses at most n_threads threads, and fewer if their weight grids don't fit in memory.
   * - Each thread grids its own items into its own weight grid: with n threads, thread k grids
   *   items k, k + n, k + 2n, ...
   * - The grids of the threads are added up in thread order.
   *
   * So the result only depends on the number of threads it uses, and with one thread it is the
   * same as gridding all items in order.
   */
  std::unique_ptr<ImageWeights> Grid(size_t n_threads, int64_t memory);

  std::string Description() const override { return "weight gridding"; }

  void Serialize(aocommon::SerialOStream& stream) const override;
  void Unserialize(aocommon::SerialIStream& stream) override;

 private:
  std::vector<MsListItem> ms_items_;
  ImageWeightsLayout layout_;
};

}  // namespace wsclean

#endif
