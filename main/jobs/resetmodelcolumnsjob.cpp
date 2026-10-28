#include "resetmodelcolumnsjob.h"

#include <vector>

#include "../../msproviders/msdatadescription.h"
#include "../../msproviders/msprovider.h"
#include "../../structures/mslistitem.h"
#include "../mshelper.h"

namespace wsclean {

void ResetModelColumns(MsHelper& ms_helper, const ImagingTableEntry& entry) {
  std::vector<MsListItem> ms_list = ms_helper.InitializeMsList(entry);
  for (MsListItem& ms : ms_list) {
    ms.ms_description->GetProvider()->ResetModelColumn();
  }
}

std::unique_ptr<JobResult> ResetModelColumnsJob::Run(JobContext& context) {
  for (const ImagingTable::Group& facet_group : facet_groups_) {
    ResetModelColumns(*ms_helper_, *facet_group.front());
  }
  return std::make_unique<EmptyJobResult>();
}

}  // namespace wsclean
