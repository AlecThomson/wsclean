#include "channelresetmodelcolumnsjob.h"

#include <cassert>

#include <aocommon/io/serialistream.h>
#include <aocommon/io/serialostream.h>

#include "../mshelper.h"

#include "../../msproviders/msdatadescription.h"

#include "../../scheduling/jobscheduler.h"
#include "../../msproviders/msprovider.h"

namespace wsclean {

bool ChannelResetModelColumnsJob::IsPossible(MsHelper& ms_helper,
                                             const ImagingTable::Groups& facet_groups) {
  for (const ImagingTable::Group& facet_group : facet_groups) {
    for (const MsListItem& item : ms_helper.InitializeMsList(*facet_group.front())) {
      // Only reordered data has a model data file per channel, which can be reset on its own.
      if (!item.ms_description->IsReordered() && !item.ms_description->IsDistributedReordered())
        return false;
    }
  }
  return true;
}

std::vector<ChannelResetModelColumnsJob> ChannelResetModelColumnsJob::Make(
    MsHelper& ms_helper, const ImagingTable::Groups& facet_groups) {
  assert(IsPossible(ms_helper, facet_groups));
  std::vector<ChannelResetModelColumnsJob> jobs;
  for (const ImagingTable::Group& facet_group : facet_groups) {
    const ImagingTableEntry& entry = *facet_group.front();
    std::vector<MsListItem> ms_list = ms_helper.InitializeMsList(entry);
    // Distribute by channel so that the same node that predicts the channel handles the reset.
    // This allows node-local-temp-dir to work for models.
    jobs.emplace_back(JobDistribution::ByChannel(entry.outputChannelIndex), std::move(ms_list));
  }
  return jobs;
}

std::unique_ptr<JobResult> ChannelResetModelColumnsJob::Run(JobContext& context) {
  context.scheduler.ResolveDistributedReordered(ms_list_);
  for (const MsListItem& item : ms_list_) {
    item.ms_description->GetProvider()->ResetModelColumn();
  }
  return std::make_unique<ChannelResetModelColumnsJobResult>();
}

void ChannelResetModelColumnsJob::Serialize(aocommon::SerialOStream& stream) const {
  stream.ObjectVector(ms_list_);
}

void ChannelResetModelColumnsJob::Unserialize(aocommon::SerialIStream& stream) {
  stream.ObjectVector(ms_list_);
}

}  // namespace wsclean
