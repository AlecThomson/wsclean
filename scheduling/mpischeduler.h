#ifndef SCHEDULING_MPI_SCHEDULER_H_
#define SCHEDULING_MPI_SCHEDULER_H_

#ifdef HAVE_MPI

#include <mutex>
#include <thread>
#include <condition_variable>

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

  /**
   * Main Run function.
   * Either sends the job to another MPI node or runs it locally.
   */
  void Run(GriddingJob&& job, std::function<void(GriddingJobResult&)> finish_callback) final;

  void Finish() final;

  void Start(size_t num_writer_groups, size_t num_parallel_jobs) final;

  std::unique_ptr<WriterLock> GetLock(size_t writer_group_index) final {
    // Since WSClean uses a static outputchannel-to-node mapping,
    // synchronisation of writes only needs to happen within a node.
    return local_scheduler_.GetLock(writer_group_index);
  }

 private:
  /**
   * Send a job to a worker node or run it on the main node
   */
  void SendToNode(size_t node, std::shared_ptr<GriddingJob> job);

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
  size_t GetNode(const GriddingJob& job, std::function<void(GriddingJobResult&)>&& callback);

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

  void ProcessGriddingResult(size_t node, size_t body_size);
  /**
   * Stores 'result' in _readyList and updates the available slots of 'node'.
   */
  void StoreResult(GriddingJobResult&& result, int node);

  bool is_running_ = false;
  bool is_finishing_ = false;
  std::condition_variable notify_;
  std::mutex mutex_;
  std::thread receive_thread_;
  /** Stores results of ready jobs. */
  std::vector<GriddingJobResult> ready_list_;
  /** Stores callbacks, indexed by task id. */
  std::map<size_t, std::function<void(GriddingJobResult&)>> callbacks_;

  /**
   * Available execution room for jobs for each node.
   * This is intially set to `room_per_node_` and is reduced/increased as jobs
   * are sent/completed.
   * A compound job; with multiple facets, counts as multiple jobs,
   * with the quantity determined by `task.num_parallel_gridders_`.
   * When room is <= 0 no further jobs are sent until room becomes > 0.
   * The room can become negative if the scheduler has sent more jobs to the
   * node than `room_per_node_` suggests it is capable of executing in parallel.
   * This situation occurs if a compound job is being sent pre-emptively. When
   * the node finishes a job, it can then immediately start with the
   * pre-emptively sent task instead of waiting for a new task. Or even start to
   * process the second in an overlapped manner as the first task starts to
   * complete.
   */
  std::vector<int> available_room_;
  int room_per_node_;
  /** Stores job size, indexed by job id. */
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
