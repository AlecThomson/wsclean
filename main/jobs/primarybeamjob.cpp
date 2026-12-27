#include "primarybeamjob.h"

#include <vector>

#include <aocommon/io/serialistream.h>
#include <aocommon/io/serialostream.h>

#include "../../io/imagefilename.h"
#include "../../scheduling/jobscheduler.h"
#include "../../structures/imageweights.h"
#include "../../structures/mslistitem.h"
#include "../../structures/primarybeam.h"
#include "../imageweightinitializer.h"
#include "../mshelper.h"
#include "../settings.h"

namespace wsclean {

namespace {
bool MakesBeam(const Settings& settings) {
  return settings.apply_primary_beam || settings.apply_facet_beam;
}
}  // namespace

bool PrimaryBeamJob::IsNeeded(const Settings& settings) {
  return MakesBeam(settings) || !settings.facet_solution_files.empty();
}

std::vector<PrimaryBeamJob> PrimaryBeamJob::Make(const Settings& settings,
                                                 const ImagingTable::Groups& facet_groups,
                                                 MsHelper& ms_helper,
                                                 ImageWeightCache& weight_cache,
                                                 const ObservationInfo& observation_info,
                                                 double l_shift, double m_shift) {
  std::vector<PrimaryBeamJob> jobs;
  for (const ImagingTable::Group& facet_group : facet_groups) {
    for (const std::shared_ptr<ImagingTableEntry>& entry : facet_group) {
      const bool is_last_polarization = entry->polarization == *settings.polarizations.rbegin();
      if (!is_last_polarization || entry->facetIndex != 0) continue;

      // A unitary beam, for facet solutions alone, needs neither the data nor
      // the weights.
      std::vector<MsListItem> ms_list;
      std::shared_ptr<ImageWeights> weights;
      if (MakesBeam(settings)) {
        ms_list = ms_helper.InitializeMsList(*entry);
        weights = InitializeWeights(settings, *entry, ms_list, weight_cache);
      }
      // Run the job on the node that grids the channel. With node local temporary
      // directories, that node holds the only copy of the reordered data of the channel.
      jobs.emplace_back(JobDistribution::ByChannel(entry->outputChannelIndex), *entry,
                        std::move(ms_list), std::move(weights), observation_info, l_shift, m_shift);
    }
  }
  return jobs;
}

std::unique_ptr<JobResult> PrimaryBeamJob::Run(JobContext& context) {
  const Settings& settings = context.settings;
  context.scheduler.ResolveDistributedReordered(ms_list_);
  PrimaryBeam primary_beam(settings);
  for (MsListItem& item : ms_list_) primary_beam.AddMS(std::move(item.ms_description));
  primary_beam.SetPhaseCentre(observation_info_.phaseCentreRA, observation_info_.phaseCentreDec,
                              l_shift_, m_shift_);
  const ImageFilename image_name(entry_.outputChannelIndex, entry_.outputIntervalIndex);
  if (MakesBeam(settings)) {
    primary_beam.MakeOrReuse(image_name, entry_, std::move(weights_), settings.field_ids[0]);
  } else {
    // This condition happens when no beam is constructed but facet
    // solutions have been applied. Make a unitary beam to be able to
    // apply the facet corrections later on.
    primary_beam.MakeUnitary(entry_, image_name, settings);
  }
  return std::make_unique<PrimaryBeamJobResult>();
}

template <typename Self, typename Stream>
void PrimaryBeamJob::SerializeImpl(Self&& self, Stream& stream) {
  stream.Object(self.entry_)
      .ObjectVector(self.ms_list_)
      .Ptr(self.weights_)
      .Object(self.observation_info_)
      .Double(self.l_shift_)
      .Double(self.m_shift_);
}

void PrimaryBeamJob::Serialize(aocommon::SerialOStream& stream) const {
  SerializeImpl(*this, stream);
}

void PrimaryBeamJob::Unserialize(aocommon::SerialIStream& stream) { SerializeImpl(*this, stream); }

}  // namespace wsclean
