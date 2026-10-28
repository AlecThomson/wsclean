#ifndef SCHEDULING_MPI_WORKER_SCHEDULER_H_
#define SCHEDULING_MPI_WORKER_SCHEDULER_H_

#include <condition_variable>
#include <mutex>
#include <set>

#include "jobscheduler.h"
#include "threadedscheduler.h"

#include "../main/settings.h"

namespace wsclean {

class MpiWorkerScheduler final : public JobScheduler {
 public:
  MpiWorkerScheduler(const class Settings& settings);

  ~MpiWorkerScheduler() override { Finish(); }

  int Rank() const { return rank_; }

  void Start(size_t n_writer_groups, size_t n_parallel_jobs) override {
    local_scheduler_.Start(n_writer_groups, n_parallel_jobs);
  }

  void Finish() override {}

  std::unique_ptr<WriterLock> GetLock(size_t writer_group_index) override {
    // Since WSClean uses a static outputchannel-to-node mapping,
    // synchronisation of writes only needs to happen within a node.
    return local_scheduler_.GetLock(writer_group_index);
  }

  void GrantLock(size_t writer_group_index);

 protected:
  /**
   * Run function for use in Worker.
   * Runs the job using the local scheduler.
   * Note: MpiWorkerScheduler ignores the callback function.
   */
  void RunJob(std::unique_ptr<Job> job, JobCallback ignored_callback) override;

 private:
  /** MPI rank / node index. */
  int rank_;

  /** Serializes MPI_Send calls from different threads. */
  std::mutex mutex_;

  /**
   * The lower-level local scheduler on an MPI node.
   * Always use a ThreadedScheduler since acquiring writer locks in the gridder
   * should use a different thread than Worker::Run().
   */
  ThreadedScheduler local_scheduler_;
};

}  // namespace wsclean

#endif  // SCHEDULING_MPI_WORKER_SCHEDULER_H_
