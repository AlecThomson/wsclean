#ifndef SCHEDULING_JOB_TRANSPORT_H_
#define SCHEDULING_JOB_TRANSPORT_H_

#include <cstddef>
#include <cstdint>
#include <mutex>
#include <string>

#include <aocommon/uvector.h>

namespace wsclean {

/**
 * Receives the outcome of the jobs that were submitted to a JobTransport. The functions may be
 * called from any thread, and ignore jobs that are not (or no longer) pending.
 */
class JobResultReceiver {
 public:
  virtual ~JobResultReceiver() = default;

  /// @param result Bytes that were written by SerializeJobResult().
  virtual void ReceiveResult(uint32_t job_id, aocommon::UVector<unsigned char>&& result) = 0;
  /// The job has no result, e.g. because its worker disappeared.
  virtual void ReceiveFailure(uint32_t job_id, const std::string& error) = 0;
};

/**
 * Carries serialized jobs to other processes and their results back, for the RemoteScheduler.
 * This is all that a framework for distributed computing has to implement to run WSClean's jobs.
 *
 * Nodes are numbered from 1, because node 0 is the main node. Jobs for a node have to run on that
 * node: nodes hold state, such as reordered data and locks for writing model data.
 */
class JobTransport {
 public:
  virtual ~JobTransport() = default;

  /// Calls JobScheduler::Start() on all nodes, and returns once they have all done so.
  virtual void Start(size_t n_writer_groups, size_t n_parallel_jobs) = 0;

  /// Sends a job, written by SerializeJob(), to a node. Should not wait for the job to finish:
  /// Deliver() or Fail() must be called exactly once when the job is done.
  virtual void Submit(size_t node, uint32_t job_id, const std::string& description,
                      const unsigned char* data, size_t size) = 0;

  /// Schedulers may be replaced during a run. Only the latest one gets results.
  void SetReceiver(JobResultReceiver* receiver) {
    std::lock_guard<std::mutex> lock(receiver_mutex_);
    receiver_ = receiver;
  }

  void Deliver(uint32_t job_id, aocommon::UVector<unsigned char>&& result) {
    std::lock_guard<std::mutex> lock(receiver_mutex_);
    if (receiver_) receiver_->ReceiveResult(job_id, std::move(result));
  }

  void Fail(uint32_t job_id, const std::string& error) {
    std::lock_guard<std::mutex> lock(receiver_mutex_);
    if (receiver_) receiver_->ReceiveFailure(job_id, error);
  }

 private:
  // Held while the receiver is called, so that it can't be destroyed meanwhile.
  std::mutex receiver_mutex_;
  JobResultReceiver* receiver_ = nullptr;
};

}  // namespace wsclean

#endif
