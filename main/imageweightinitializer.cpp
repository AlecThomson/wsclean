#include "imageweightinitializer.h"

#include <aocommon/logger.h>

#include "../io/imagefilename.h"
#include "../io/imageweightcache.h"

#include "../msproviders/msprovider.h"

#include "../scheduling/jobplacement.h"

#include "../structures/imageweights.h"
#include "../structures/imagingtable.h"
#include "../structures/mslistitem.h"

#include "jobs/weightgriddingjob.h"
#include "mshelper.h"
#include "settings.h"

using aocommon::Logger;
using schaapcommon::reordering::MSSelection;

namespace wsclean {

std::shared_ptr<ImageWeights> InitializeWeights(const Settings& settings,
                                                const ImagingTableEntry& entry,
                                                const std::vector<MsListItem>& ms_list,
                                                ImageWeightCache& cache) {
  if (settings.mf_weighting) {
    return cache.GetMFWeights();
  } else {
    std::shared_ptr<ImageWeights> weights =
        cache.Get(ms_list, entry.outputChannelIndex, entry.outputIntervalIndex);
    if (settings.is_weight_image_saved) {
      const std::string prefix = ImageFilename::GetPSFPrefix(settings, entry.outputChannelIndex,
                                                             entry.outputIntervalIndex);
      weights->Save(prefix + "-weights.fits");
    }
    return weights;
  }
}

std::vector<WeightGriddingJob> MakeMfWeightGriddingJobs(const Settings& settings,
                                                        const ImagingTable& imaging_table,
                                                        const ImageWeightCache& cache,
                                                        MsHelper& ms_helper) {
  Logger::Info << "Precalculating MF weights for " << settings.weight_mode.ToString()
               << " weighting...\n";
  const std::vector<NodeChannels> nodes = JobPlacement::PerNode(settings);
  std::vector<size_t> job_of_channel(settings.channels_out);
  for (size_t job_index = 0; job_index != nodes.size(); ++job_index) {
    for (size_t channel : nodes[job_index].channels) job_of_channel[channel] = job_index;
  }
  std::vector<std::vector<MsListItem>> items_per_job(nodes.size());
  for (const ImagingTable::Group& group : imaging_table.SquaredGroups()) {
    const ImagingTableEntry& entry = *group.front();
    std::vector<MsListItem>& items = items_per_job[job_of_channel[entry.outputChannelIndex]];
    for (MsListItem& item : ms_helper.InitializeMsList(entry)) items.emplace_back(std::move(item));
  }
  std::vector<WeightGriddingJob> jobs;
  for (size_t job_index = 0; job_index != nodes.size(); ++job_index) {
    jobs.emplace_back(JobDistribution::ByChannel(nodes[job_index].channels.front()),
                      std::move(items_per_job[job_index]), cache.GetLayout());
  }
  return jobs;
}

void FinishMfWeights(const Settings& settings, std::vector<std::unique_ptr<ImageWeights>> weights,
                     ImageWeightCache& cache) {
  std::vector<const ImageWeights*> other_weights;
  for (size_t index = 1; index != weights.size(); ++index) {
    other_weights.push_back(weights[index].get());
  }
  weights.front()->Add(other_weights);
  std::unique_ptr<ImageWeights> mf_weights = std::move(weights.front());
  weights.clear();

  mf_weights->FinishGridding();
  cache.SetMFWeights(std::move(mf_weights));
  if (settings.is_weight_image_saved)
    cache.GetMFWeights()->Save(settings.prefix_name + "-weights.fits");
}

}  // namespace wsclean
