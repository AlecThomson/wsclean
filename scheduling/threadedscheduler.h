#ifndef SCHEDULING_THREADED_SCHEDULER_H_
#define SCHEDULING_THREADED_SCHEDULER_H_

#include <atomic>
#include <memory>
#include <mutex>
#include <string>
#include <thread>

#include <aocommon/taskqueue.h>

#include "jobscheduler.h"

#include "../structures/resources.h"
#include "../system/completionsignal.h"

namespace wsclean {

class ThreadedScheduler final : public JobScheduler {
 public:
  /**
   * @param forward_results If set, the callback of a job is called from the thread that ran it, as
   * soon as it finishes, and an error of a job is passed in its result instead of being thrown. The
   * MPI schedulers use this to forward the results. Otherwise, callbacks are called by Run() and
   * Finish() in the calling thread, which also throw the errors of jobs.
   */
  ThreadedScheduler(size_t n_parallel_jobs, const class Settings& settings,
                    bool forward_results = false);
  ~ThreadedScheduler();

  void Finish() override;

  void Start(size_t n_writer_groups, size_t n_parallel_jobs) override;

  std::unique_ptr<WriterLock> GetLock(size_t writer_group_index) override;

 protected:
  /// Gridding jobs are queued as a job per facet, or as one job that grids all
  /// facets with shared reads and writes. Other jobs are queued as they are.
  void RunJob(std::unique_ptr<Job> job, JobCallback finish_callback) override;

 private:
  class ThreadedWriterLock final : public WriterLock {
   public:
    explicit ThreadedWriterLock(ThreadedScheduler& scheduler, size_t writer_group_index)
        : scheduler_{scheduler}, writer_group_index_{writer_group_index} {
      scheduler.writer_group_locks_[writer_group_index].lock();
    }

    ~ThreadedWriterLock() override { scheduler_.writer_group_locks_[writer_group_index_].unlock(); }

   private:
    ThreadedScheduler& scheduler_;
    size_t writer_group_index_;
  };

  friend class ThreadedWriterLock;

  /// Contains all data for a single job.
  struct JobData {
    std::unique_ptr<Job> job;
    std::unique_ptr<JobResult> result;
    /// Protects result, error, finished_part_count and run_timings.
    std::mutex result_mutex;
    /// The error of the first part of the job that failed, in MPI mode.
    std::string error;
    /// The number of parts (facets, for gridding jobs) that the queue entries
    /// of the job cover, and how many of them have finished.
    std::size_t part_count = 0;
    std::atomic<std::size_t> finished_part_count = 0;
    /// When the parts of the job ran, see JobResult::run_timings.
    std::vector<JobRunTiming> run_timings;
    JobCallback callback;
    /// Used when a job is stolen by a batch gridding job that finishes, see
    /// TryStealJob().
    std::shared_ptr<CompletionSignal> lock_excess_scheduler_jobs;
  };

  /// Process all jobs from the queue as they become available.
  /// Calls @ref ProcessJob() for each job.
  void ProcessQueue();
  /// Perform processing for an individual queued job.
  void ProcessJob(size_t job_id, const std::vector<size_t>& facet_indexes, JobData& job_data,
                  std::shared_ptr<CompletionSignal>& lock_excess_jobs,
                  std::unique_ptr<MSGridderManagerScheduler> scheduler = nullptr);
  /// Attempt to immediately pop a job from the queue and call @ref
  /// ProcessJob() on it using the passed in resources of a currently running
  /// job. This allows for the resources of jobs that are near completion to
  /// be reused in an overlapped way by the next job to improve throughput.
  bool TryStealJob(std::shared_ptr<CompletionSignal>& parent_job_completion_signal,
                   std::shared_ptr<CompletionSignal>& signal_stolen_job_completion,
                   std::unique_ptr<MSGridderManagerScheduler>& parent_scheduler);
  /// Execute post-processing callback on any jobs that have completed and
  /// queued as ready.
  void ProcessReadyList();

  /// The first value of the pair is the unique id of the job, for looking up
  /// the job and its callback in job_data_map_.
  /// The second value contains the indices of the facet(s) that the entry covers.
  using JobQueueType = aocommon::TaskQueue<std::pair<size_t, std::vector<size_t>>>;

  void FinishJobQueue();

  /// Protects job_data_map_, latest_exception_ and ready_list_.
  std::mutex mutex_;
  std::vector<std::thread> thread_list_;
  /// Stores the data for the pending jobs.
  /// The map is indexed by the unique_id of the job.
  std::map<std::size_t, JobData> job_data_map_;
  /// FIFO queue for the jobs.
  /// A gridding job without shared reads or writes has an entry per facet.
  std::shared_ptr<JobQueueType> job_queue_;
  /// Stores the unique_id for jobs that are complete, so the main thread
  /// can execute the callback.
  std::vector<size_t> ready_list_;
  /// Stores the latest exception that occurred while running a job in a
  /// thread, so the scheduler can rethrow it in the main thread.
  std::exception_ptr latest_exception_;
  std::vector<std::mutex> writer_group_locks_;

  Resources resources_per_job_;
  size_t n_parallel_jobs_ = 0;
  const bool forward_results_;
};

}  // namespace wsclean

#endif
