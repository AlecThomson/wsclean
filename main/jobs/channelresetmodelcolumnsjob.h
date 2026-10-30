#ifndef MAIN_JOBS_CHANNEL_RESET_MODEL_COLUMNS_JOB_H_
#define MAIN_JOBS_CHANNEL_RESET_MODEL_COLUMNS_JOB_H_

#include <cstddef>
#include <memory>
#include <string>
#include <vector>

#include "../../scheduling/job.h"
#include "../../structures/imagingtable.h"
#include "../../structures/mslistitem.h"
#include "../mshelper.h"

namespace wsclean {

// Empty result. ChannelResetModelColumnsJob has nothing to return.
class ChannelResetModelColumnsJobResult final : public JobResult {
 public:
  void Serialize(aocommon::SerialOStream& stream) const override {}
  void Unserialize(aocommon::SerialIStream& stream) override {}
};

/**
 * Resets the model data of one facet group.
 * This is only possible with reordered data, where each channel has its own
 * model data file, otherwise the channels share the model column of the measurement set and
 * ResetModelColumnsJob must be used instead.
 *
 * It holds copies of everything it needs, so that it can run distributed on any node.
 */
class ChannelResetModelColumnsJob final : public DistributableJob {
 public:
  using Result = ChannelResetModelColumnsJobResult;

  ChannelResetModelColumnsJob() = default;
  ChannelResetModelColumnsJob(JobDistribution distribution, std::vector<MsListItem> ms_list)
      : DistributableJob(distribution), ms_list_(std::move(ms_list)) {}

  /**
   * True if every measurement set of the facet groups is reordered, so that the model data can be
   * reset with these jobs. Otherwise, e.g. if only some measurement sets are reordered, it must be
   * reset with a ResetModelColumnsJob instead.
   */
  static bool IsPossible(MsHelper& ms_helper, const ImagingTable::Groups& facet_groups);

  /**
   * Makes a job for the first entry of each facet group. Caller responsible for ensuring that
   * IsPossible() is true.
   */
  static std::vector<ChannelResetModelColumnsJob> Make(MsHelper& ms_helper,
                                                       const ImagingTable::Groups& facet_groups);

  std::unique_ptr<JobResult> Run(JobContext& context) override;

  std::string Description() const override { return "channel reset model columns job"; }

  void Serialize(aocommon::SerialOStream& stream) const override;
  void Unserialize(aocommon::SerialIStream& stream) override;

 private:
  std::vector<MsListItem> ms_list_;
};

}  // namespace wsclean

#endif
