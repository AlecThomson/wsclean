#include "primarybeamjob.h"

#include <vector>

#include "../../io/imagefilename.h"
#include "../../structures/imageweights.h"

#include "../../scheduling/jobscheduler.h"
#include "../../structures/mslistitem.h"
#include "../imageweightinitializer.h"
#include "../mshelper.h"
#include "../settings.h"

namespace wsclean {

bool PrimaryBeamJob::IsNeeded(const Settings& settings) {
  return settings.applyPrimaryBeam || settings.applyFacetBeam ||
         !settings.facetSolutionFiles.empty();
}

std::unique_ptr<JobResult> PrimaryBeamJob::Run(JobContext& context) {
  const Settings& settings = context.settings;
  auto result = std::make_unique<Result>();
  if (!IsNeeded(settings)) return result;

  for (const ImagingTable::Group& facet_group : facet_groups_) {
    for (const std::shared_ptr<ImagingTableEntry>& entry : facet_group) {
      const bool is_last_polarization = entry->polarization == *settings.polarizations.rbegin();
      if (!is_last_polarization) continue;

      const ImageFilename image_name(entry->outputChannelIndex, entry->outputIntervalIndex);
      // With -distributed-reorder, the list is left unresolved. The settings do not allow using
      // a beam together with distributed reordering, and facet solutions alone only need a
      // unitary beam, which reads no data.
      std::vector<MsListItem> ms_list = ms_helper_->InitializeMsList(*entry);
      std::shared_ptr<ImageWeights> weights =
          InitializeWeights(settings, *entry, ms_list, *weight_cache_);
      result->primary_beam = std::make_unique<PrimaryBeam>(settings);
      for (MsListItem& item : ms_list) result->primary_beam->AddMS(std::move(item.ms_description));
      result->primary_beam->SetPhaseCentre(observation_info_.phaseCentreRA,
                                           observation_info_.phaseCentreDec, l_shift_, m_shift_);
      // Only generate beam images for facetIndex == 0 in facet group
      if (entry->facetIndex == 0) {
        if (settings.applyPrimaryBeam || settings.applyFacetBeam) {
          result->primary_beam->MakeOrReuse(image_name, *entry, std::move(weights),
                                            settings.fieldIds[0]);
        } else {
          // This condition happens when no beam is constructed but facet
          // solutions have been applied. Make a unitary beam to be able to
          // apply the facet corrections later on.
          result->primary_beam->MakeUnitary(*entry, image_name, settings);
        }
      }
    }
  }
  return result;
}

}  // namespace wsclean
