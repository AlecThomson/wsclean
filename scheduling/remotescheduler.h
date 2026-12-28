#ifndef SCHEDULING_REMOTE_SCHEDULER_H_
#define SCHEDULING_REMOTE_SCHEDULER_H_

#include <condition_variable>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

#include "jobscheduler.h"
#include "jobtransport.h"
#include "threadedscheduler.h"

namespace wsclean {

/**
 * Distributes jobs over nodes, like the MPIScheduler, but leaves the communication to a
 * JobTransport. Jobs for the main node run in a local ThreadedScheduler.
 *
 * All callbacks run in the thread that calls Run() and Finish().
 */
class RemoteScheduler final : public JobScheduler, private JobResultReceiver {
 public:
  RemoteScheduler(const Settings& settings, JobTransport& transport);
  ~RemoteScheduler() override;

  void Start(size_t n_writer_groups, size_t n_parallel_jobs) override;
  void Finish() override;

  std::unique_ptr<WriterLock> GetLock(size_t writer_group_index) override {
    // An output channel is always handled by the same node, so writes only have to be
    // synchronized within a node.
    return local_scheduler_.GetLock(writer_group_index);
  }

 protected:
  void RunJob(std::unique_ptr<Job> job, JobCallback finish_callback) override;

 private:
  struct PendingJob {
    JobCallback callback;
    std::string description;
    size_t node;
    // True if the job takes one of the slots of its node.
    bool uses_room;
  };

  void ReceiveResult(uint32_t job_id, aocommon::UVector<unsigned char>&& result) override;
  void ReceiveFailure(uint32_t job_id, const std::string& error) override;

  void StoreResult(uint32_t job_id, std::unique_ptr<JobResult> result);
  /// Calls the callbacks of the jobs that are ready. Releases the lock while a callback runs.
  void ProcessReadyList(std::unique_lock<std::mutex>& lock);
  /// Calls the callbacks of all jobs, waiting for those that are not ready yet.
  void WaitForJobs();

  JobTransport& transport_;
  // Protects all fields below, except local_scheduler_.
  std::mutex mutex_;
  std::condition_variable notify_;
  std::map<uint32_t, PendingJob> pending_jobs_;
  std::vector<std::pair<PendingJob, std::unique_ptr<JobResult>>> ready_list_;
  // The number of jobs that can still be sent to each node. It limits how many jobs, with their
  // images, are in memory at once.
  std::vector<size_t> available_room_;
  // Describes the first job that failed, if any.
  std::string job_error_;

  // Last, so that its threads stop before the fields that they use are destroyed.
  ThreadedScheduler local_scheduler_;
};

}  // namespace wsclean

#endif
