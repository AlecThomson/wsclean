#ifndef WSCLEAN_IMAGE_WEIGHT_INITIALIZER_H_
#define WSCLEAN_IMAGE_WEIGHT_INITIALIZER_H_

#include <memory>
#include <vector>

namespace wsclean {

class ImageWeights;
class ImageWeightCache;
class ImagingTable;
class ImagingTableEntry;
class MsHelper;
class MsListItem;
class Settings;
class WeightGriddingJob;

std::shared_ptr<ImageWeights> InitializeWeights(const Settings& settings,
                                                const ImagingTableEntry& entry,
                                                const std::vector<MsListItem>& ms_list,
                                                ImageWeightCache& cache);

/**
 * Makes the jobs that grid the MF weights (-mf-weighting). Each node that handles output channels
 * gets one job, which grids the data of those channels. That way every node only reads its own
 * data. Without MPI there is a single job.
 */
std::vector<WeightGriddingJob> MakeMfWeightGriddingJobs(const Settings& settings,
                                                        const ImagingTable& imaging_table,
                                                        const ImageWeightCache& cache,
                                                        MsHelper& ms_helper);

/**
 * Adds up the weight grids of the jobs of MakeMfWeightGriddingJobs() in job order, finishes them
 * and stores them in the cache. Because the order is fixed, the result only depends on the number
 * of jobs and their threads, see WeightGriddingJob::Grid().
 */
void FinishMfWeights(const Settings& settings, std::vector<std::unique_ptr<ImageWeights>> weights,
                     ImageWeightCache& cache);

}  // namespace wsclean

#endif
