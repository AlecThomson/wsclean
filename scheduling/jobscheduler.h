#ifndef SCHEDULING_JOB_SCHEDULER_H_
#define SCHEDULING_JOB_SCHEDULER_H_

#include <atomic>
#include <cassert>
#include <concepts>
#include <cstdint>
#include <deque>
#include <filesystem>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "griddingjob.h"
#include "griddingjobresult.h"
#include "job.h"
#include "jobmetrics.h"

#include "../gridding/h5solutiondata.h"
#include "../io/imagecaches.h"
#include "../main/settings.h"
#include "../structures/mslistitem.h"
#include "../msproviders/reordering/reorderedhandle.h"
#include "../structures/resources.h"

namespace wsclean {

class MSGridderManagerScheduler;

/**
 * Runs jobs, on this node or, with MPI, distributed over nodes. See the Job class for
 * how jobs relate to the tasks that they may be divided into.
 */
class JobScheduler {
 public:
  class WriterLock {
   public:
    virtual ~WriterLock() = default;
  };

 public:
  explicit JobScheduler(const Settings& settings);

  virtual ~JobScheduler();

  const Settings& GetSettings() const { return settings_; }

  void SetWriterLockManager(JobScheduler& manager) { writer_lock_manager_ = &manager; }

  /**
   * Makes the scheduler record the timings of the jobs that are submitted to it in metrics, which
   * must outlive the scheduler. Without metrics, no timings are recorded.
   */
  void SetMetrics(JobMetrics* metrics) { metrics_ = metrics; }

  /**
   * Lets this node take ownership of reordered data that a job wrote on it, see
   * ReorderPieceJob. The scheduler keeps the handle until it is destroyed, which
   * also removes the part files again (unless keep_files is set), and removes the
   * given directory once it is empty.
   */
  void RegisterReorderedHandle(size_t ms_index, std::vector<size_t> output_channels,
                               ReorderedHandle&& handle, std::filesystem::path directory,
                               bool keep_files) {
    std::lock_guard<std::mutex> lock(reordered_handles_mutex_);
    reordered_handles_.emplace_back(ms_index, std::move(output_channels), std::move(directory),
                                    std::move(handle), keep_files);
  }

  // The handle of the piece that this node wrote, see ReorderPieceJob. The requested
  // output channel is the part with the returned index. Returns a copy, so that no
  // reference into the registry escapes the lock. Throws if this node did not write
  // the output channel of the measurement set.
  ReorderedHandle GetReorderedHandle(size_t ms_index, size_t output_channel,
                                     size_t& part_index) const {
    std::lock_guard<std::mutex> lock(reordered_handles_mutex_);
    for (const OwnedReorderedData& data : reordered_handles_) {
      if (data.Matches(ms_index, output_channel, part_index)) return data.Handle();
    }
    throw std::runtime_error("Requested reordered data of measurement set " +
                             std::to_string(ms_index) + ", output channel " +
                             std::to_string(output_channel) +
                             ", which was not written on this node");
  }

  // Replaces the distributed-reordered descriptions of the list by the concrete
  // descriptions of the pieces that this node wrote. Called once on the node that
  // executes the job, before the providers are used: by the scheduler, before a
  // gridding job is split into per-facet tasks, and by the remaining jobs at the
  // start of their Run().
  void ResolveDistributedReordered(std::vector<MsListItem>& items) const {
    for (MsListItem& item : items) {
      const MSDataDescription& description = *item.ms_description;
      if (description.IsDistributedReordered()) {
        size_t part_index;
        ReorderedHandle handle =
            GetReorderedHandle(description.MsIndex(), description.OutputChannelIndex(), part_index);
        item.ms_description = MSDataDescription::ForReordered(std::move(handle), part_index,
                                                              description.Polarization(), true);
      }
    }
  }

  /**
   * Returns the image cache (PSF or residual) of the given interval, creating
   * it if it does not exist yet; see ImageCacheRegistry::GetOrCreate(). The
   * cache is shared with the gridding code that runs through this scheduler and
   * lives as long as this scheduler does.
   */
  CachedImageSet* GetImageCache(ImageCacheRegistry::Kind kind, size_t interval_index,
                                bool has_facets,
                                const std::function<WSCFitsWriter()>& create_writer) {
    return image_cache_registry_->GetOrCreate(kind, interval_index, settings_, has_facets,
                                              create_writer);
  }

  /**
   * Makes this scheduler use the image caches of owner instead of its own.
   * Used by the MPIScheduler, which runs the jobs of the main node through a
   * local scheduler: the gridding code of that scheduler and WSClean must
   * share the caches. The owner must outlive this scheduler.
   */
  void ShareImageCacheRegistry(JobScheduler& owner) {
    image_cache_registry_ = owner.image_cache_registry_;
  }

  /**
   * Prepares running jobs. Call this function before scheduling jobs; for
   * predict jobs, it also initializes the writer locks.
   *
   * @param n_writer_groups The number of writer groups.
   * @param n_parallel_jobs The number of jobs that run in parallel on a
   * node. Each job uses the resources of one slot, which is a part of the
   * resources of the node. See also NParallelGriddingJobs().
   */
  virtual void Start(size_t n_writer_groups, size_t n_parallel_jobs) = 0;

  /**
   * Obtains a lock for the given @p writer_group_index.
   * @return A lock object. Destroying the object releases the lock.
   */
  virtual std::unique_ptr<WriterLock> GetLock([[maybe_unused]] size_t writer_group_index) {
    return nullptr;
  }

  // Receives the result of a job, see Run().
  using JobCallback = std::function<void(std::unique_ptr<JobResult>)>;

  /**
   * Add the given job to the queue of jobs to be run. After finishing
   * the job, the callback is called with the result. The callback will
   * always run in the thread of the caller.
   * Depending on the type of job scheduler, this call might block.
   *
   * A job without an id (Job::kUnassignedId) gets a new id. Ids are unique
   * and increasing during the whole run, also when schedulers are replaced.
   */
  void Run(std::unique_ptr<Job> job, JobCallback finish_callback) {
    if (job->unique_id == Job::kUnassignedId) job->unique_id = next_job_id_++;
    if (metrics_) finish_callback = metrics_->Track(*job, std::move(finish_callback));
    RunJob(std::move(job), std::move(finish_callback));
  }

  /**
   * Typed version of Run(): runs a job of type JobT, of which the callback
   * receives the result as JobT::Result&.
   */
  template <typename JobT, typename Callback>
    requires std::derived_from<std::decay_t<JobT>, Job>
  void Run(JobT&& job, Callback finish_callback) {
    using ResultT = typename std::decay_t<JobT>::Result;
    Run(std::make_unique<std::decay_t<JobT>>(std::forward<JobT>(job)),
        [finish_callback = std::move(finish_callback)](std::unique_ptr<JobResult> result) mutable {
          assert(dynamic_cast<ResultT*>(result.get()));
          finish_callback(static_cast<ResultT&>(*result));
        });
  }

  /**
   * Block until all jobs have finished.
   */
  virtual void Finish() = 0;

  /**
   * Make the job scheduler according to the settings.
   */
  static std::unique_ptr<JobScheduler> Make(const Settings& settings);

 protected:
  Resources GetResources() const;

  // Schedules a job, which has an id, see Run().
  virtual void RunJob(std::unique_ptr<Job> job, JobCallback finish_callback) = 0;

  /**
   * Run the provided job with the specified resources.
   * @param job A possibly compound gridding job.
   *        RunDirect() moves large values for the given facets out of the job.
   * @param facet_indices A list with the indices of the facets which should be
   *        gridded: all facets of a batched gridding job, or otherwise a
   *        single facet, in which case the ThreadedScheduler does multiple
   *        RunDirect calls for different facets in parallel.
   * @param resources Resources for creating the gridder.
   * @param result [out] Storage for gridding result.
   *        result.facets should have an entry for each facet.
   *        RunDirect() only updates the result for the given facet indices.
   *        When the first facet index is 0, it also updates the generic
   *        result part, which is equal for all facets.
   * @param result_mutex Protects concurrent accesses to result fields that
   *        are updated for each facet.
   */
  void RunDirect(
      GriddingJob& job, const std::vector<size_t>& facet_indices, const Resources& resources,
      GriddingJobResult& result, std::mutex& result_mutex,
      std::function<void(std::unique_ptr<MSGridderManagerScheduler>&)> signal_last_work_has_started,
      std::unique_ptr<MSGridderManagerScheduler> scheduler = nullptr);

 private:
  const Settings& settings_;

  H5SolutionData solution_data_;

  /**
   * Writer lock manager for the scheduler.
   * By default, it equals the 'this' pointer.
   * When the JobScheduler is used within an MPIScheduler,
   * it may point to the MPIScheduler.
   */
  JobScheduler* writer_lock_manager_;

  JobMetrics* metrics_ = nullptr;

  /**
   * Image caches of this node, created on demand per (kind, interval)
   * by WSClean and by the MSGridderManagers that RunDirect creates.
   * image_cache_registry_ points to own_image_cache_registry_, unless
   * ShareImageCacheRegistry() was called.
   */
  ImageCacheRegistry own_image_cache_registry_;
  ImageCacheRegistry* image_cache_registry_ = &own_image_cache_registry_;

  // The reordered data that jobs of this node wrote, see
  // RegisterReorderedHandle(). Destroying it releases the handles, which removes
  // the part files, and removes the directories. The entries live in a deque,
  // which never relocates them, so references into them stay valid; they are
  // therefore neither copyable nor movable.
  class OwnedReorderedData {
   public:
    OwnedReorderedData(size_t ms_index, std::vector<size_t> output_channels,
                       std::filesystem::path path, ReorderedHandle&& reordered, bool keep)
        : ms_index_(ms_index),
          output_channels_(std::move(output_channels)),
          directory_(std::move(path)),
          handle_(std::move(reordered)),
          keep_files_(keep) {}

    ~OwnedReorderedData();

    OwnedReorderedData(const OwnedReorderedData&) = delete;
    OwnedReorderedData& operator=(const OwnedReorderedData&) = delete;

    // True if this entry contains the given output channel of the given
    // measurement set; sets part_index to the part index of that channel.
    bool Matches(size_t ms_index, size_t output_channel, size_t& part_index) const {
      for (size_t index = 0; index != output_channels_.size(); ++index) {
        if (ms_index_ == ms_index && output_channels_[index] == output_channel) {
          part_index = index;
          return true;
        }
      }
      return false;
    }

    const ReorderedHandle& Handle() const { return handle_; }

   private:
    size_t ms_index_;
    std::vector<size_t> output_channels_;
    std::filesystem::path directory_;
    ReorderedHandle handle_;
    bool keep_files_;
  };
  mutable std::mutex reordered_handles_mutex_;
  std::deque<OwnedReorderedData> reordered_handles_;

  /**
   * Instead of deleting schedulers after use keep a reusable cache. That way we
   * can re-use them across the entire program run (if doing e.g. multiple major
   * cycles) Rather then repeatedly creating/destroying threading resources.
   */
  std::mutex scheduler_creation_mutex_;
  std::map<size_t, std::deque<std::unique_ptr<MSGridderManagerScheduler>>> scheduler_cache_;

  // The id for the next job that is submitted without one. It is shared by
  // all schedulers, so that ids are unique during the whole run.
  inline static std::atomic<uint32_t> next_job_id_ = Job::kUnassignedId + 1;
};

}  // namespace wsclean

#endif
