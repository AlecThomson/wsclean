#ifndef SCHEDULING_MPI_SCHEDULER_H_
#define SCHEDULING_MPI_SCHEDULER_H_

#ifdef HAVE_MPI

#include <mutex>
#include <thread>
#include <condition_variable>
#include <cstdint>
#include <memory>
#include <string>
#include <utility>

#include <aocommon/queue.h>
#include <aocommon/uvector.h>

#include <schaapcommon/threading/threadpool.h>

#include "jobscheduler.h"
#include "threadedscheduler.h"

namespace wsclean {

class MPIScheduler final : public JobScheduler {
 public:
  MPIScheduler(const Settings& settings);
  ~MPIScheduler() final {
    send_task_queue_.Finish();
    Finish();
    send_thread_pool_.FinishParallelExecution();
  }

  void Finish() final;

  void Start(size_t n_writer_groups, size_t n_parallel_jobs) final;

  std::unique_ptr<WriterLock> GetLock(size_t writer_group_index) final {
    // Since WSClean uses a static outputchannel-to-node mapping,
    // synchronisation of writes only needs to happen within a node.
    return local_scheduler_.GetLock(writer_group_index);
  }

 protected:
  /**
   * Either sends the job to another MPI node or runs it locally.
   */
  void RunJob(std::unique_ptr<Job> job, JobCallback finish_callback) final;

 private:
  /**
   * Send a job to a worker node or run it on the main node
   */
  void SendToNode(size_t node, std::unique_ptr<Job> job);

  /**
   * Wait until results are available and push these to the 'ready list'.
   * The loop ends when Finish() is called and all jobs are finished.
   * This function runs in a separate thread.
   */
  void ReceiveLoop();

  /**
   * Gets a node index for executing a (compound) job according
   * to the channel to index mapping.
   * Updates the number of jobs assigned to the node and stores
   * the callback function.
   * @return The index of the node executing the job.
   */
  size_t GetNode(const Job& job, JobCallback&& finish_callback);

  /**
   * If any results are available, call the callback functions and remove these
   * results from the ready list. This function
   * should be called by the main thread only, so that the user of the MPI
   * scheduler does not need to synchronize.
   *
   * This function is UNSYNCHRONIZED: the caller should
   * hold the mutex locked while calling it.
   */
  void ProcessReadyList_UNSYNCHRONIZED();

  /**
   * Return true if any jobs are still running on worker nodes.
   * Remember that the return value is independent of the state of the
   * main node: when the main node is gridding, it will nevertheless
   * return false if the other nodes are not running jobs.
   *
   * This function is UNSYNCHRONIZED: the caller should
   * hold the mutex locked while calling it.
   */
  bool AWorkerIsRunning_UNSYNCHRONIZED();

  void ProcessJobResult(size_t node, size_t body_size);

  // Throws if a job failed on any node, see JobResult::error. Since jobs
  // that failed are not passed to their callback, the run can not continue.
  void ThrowIfAJobFailed();
  /**
   * Stores 'result' in ready_list_ and updates the available slots of 'node'.
   */
  void StoreResult(uint32_t job_id, std::unique_ptr<JobResult> result, int node);

  bool is_running_ = false;
  bool is_finishing_ = false;
  std::condition_variable notify_;
  std::mutex mutex_;
  std::thread receive_thread_;
  /** Stores results of ready jobs. */
  std::vector<std::pair<uint32_t, std::unique_ptr<JobResult>>> ready_list_;
  // A job that has been sent to a node, and of which the result is awaited.
  struct PendingJob {
    JobCallback callback;
    // For error messages, see Job::Description().
    std::string description;
    size_t node;
  };
  /** Stores the pending jobs, indexed by job id. */
  std::map<size_t, PendingJob> pending_jobs_;
  /**
   * Describes the first job that failed, if any. Results with an error are
   * not passed to their callback.
   */
  std::string job_error_;

  /**
   * Available execution room for jobs for each node.
   * This is intially set to `room_per_node_` and is reduced/increased as jobs
   * are sent/completed. When room is <= 0 no further jobs are sent until room
   * becomes > 0.
   */
  std::vector<int> available_room_;
  int room_per_node_;
  /**
   * The room that each job takes, indexed by job id: 1 for distributable
   * jobs, 0 for jobs that are not limited by the room.
   */
  std::map<size_t, size_t> job_size_;

  /**
   * Prevent more than one concurrent send per node at a time.
   */
  aocommon::UVector<bool> node_is_sending_;

  /**
   * The lower-level local scheduler on an MPI node.
   * Using the threaded scheduler ensures that gridding uses a separate thread.
   */
  ThreadedScheduler local_scheduler_;

  /**
   * Internal queue of send operations, to send multiple jobs in parallel.
   */
  schaapcommon::ThreadPool send_thread_pool_;
  aocommon::TaskQueue<std::function<void()>> send_task_queue_;
};

}  // namespace wsclean

#endif  // HAVE_MPI

#endif  // MPI_SCHEDULER_H
