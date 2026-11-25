#include "weightgriddingjob.h"

#include <algorithm>

#include <aocommon/io/serialistream.h>
#include <aocommon/io/serialostream.h>

#include <schaapcommon/threading/dynamicfor.h>

#include "../../msproviders/msprovider.h"

#include "../../scheduling/jobscheduler.h"

namespace wsclean {

void WeightGriddingJobResult::Serialize(aocommon::SerialOStream& stream) const {
  stream.Ptr(weights);
}

void WeightGriddingJobResult::Unserialize(aocommon::SerialIStream& stream) { stream.Ptr(weights); }

std::unique_ptr<JobResult> WeightGriddingJob::Run(JobContext& context) {
  context.scheduler.ResolveDistributedReordered(ms_items_);
  auto result = std::make_unique<Result>();
  result->weights = Grid(context.resources.NCpus(), context.resources.Memory());
  return result;
}

std::unique_ptr<ImageWeights> WeightGriddingJob::Grid(size_t n_threads, int64_t memory) {
  const size_t max_parts_in_memory = memory / std::max<size_t>(1, layout_.MemorySize());
  const size_t n_parts =
      std::max<size_t>(1, std::min({n_threads, max_parts_in_memory, ms_items_.size()}));
  std::vector<std::unique_ptr<ImageWeights>> weights_per_part(n_parts);
  schaapcommon::DynamicFor<size_t> loop;
  loop.Run(0, n_parts, [&](size_t part) {
    weights_per_part[part] = std::make_unique<ImageWeights>(layout_);
    for (size_t index = part; index < ms_items_.size(); index += n_parts) {
      weights_per_part[part]->Grid(*ms_items_[index].ms_description->GetProvider());
    }
  });
  std::vector<const ImageWeights*> other_weights;
  for (size_t part = 1; part != n_parts; ++part) {
    other_weights.push_back(weights_per_part[part].get());
  }
  weights_per_part.front()->Add(other_weights);
  return std::move(weights_per_part.front());
}

void WeightGriddingJob::Serialize(aocommon::SerialOStream& stream) const {
  stream.ObjectVector(ms_items_).Object(layout_);
}

void WeightGriddingJob::Unserialize(aocommon::SerialIStream& stream) {
  stream.ObjectVector(ms_items_).Object(layout_);
}

}  // namespace wsclean
