#include "remotescheduler.h"

#include <cassert>
#include <exception>
#include <stdexcept>

#include <aocommon/io/serialistream.h>
#include <aocommon/io/serialostream.h>
#include <aocommon/logger.h>

#include "jobserialization.h"

using aocommon::Logger;

namespace wsclean {

namespace {
// The local scheduler passes results and errors on to this scheduler, see ThreadedScheduler().
constexpr bool kForwardResults = true;
}  // namespace

RemoteScheduler::RemoteScheduler(const Settings& settings, JobTransport& transport)
    : JobScheduler(settings),
      transport_(transport),
      available_room_(settings.n_mpi_nodes, settings.parallel_gridding + 1),
      local_scheduler_(settings.parallel_gridding, settings, kForwardResults) {
  local_scheduler_.SetWriterLockManager(*this);
  // The jobs of the main node must store their images in the caches that WSClean reads from.
  local_scheduler_.ShareImageCacheRegistry(*this);
  transport_.SetReceiver(this);
}

RemoteScheduler::~RemoteScheduler() {
  try {
    Finish();
  } catch (std::exception& e) {
    Logger::Error << std::string("Exception during destruction of RemoteScheduler:\n") + e.what() +
                         "\n";
  }
  transport_.SetReceiver(nullptr);
}

void RemoteScheduler::Start(size_t n_writer_groups, size_t n_parallel_jobs) {
  {
    std::lock_guard<std::mutex> lock(mutex_);
    assert(pending_jobs_.empty());
    // Leave room for one job that waits at the node, so that the node doesn't idle while the next
    // job is sent.
    available_room_.assign(available_room_.size(), n_parallel_jobs + 1);
  }
  transport_.Start(n_writer_groups, n_parallel_jobs);
  local_scheduler_.Start(n_writer_groups, n_parallel_jobs);
}

void RemoteScheduler::RunJob(std::unique_ptr<Job> job, JobCallback finish_callback) {
  const uint32_t job_id = job->unique_id;
  const std::string description = job->Description();
  size_t node = 0;
  const auto* distributable_job = dynamic_cast<const DistributableJob*>(job.get());
  if (distributable_job) {
    if (!distributable_job->Distribution()) {
      throw std::logic_error("The " + description + " job has no distribution");
    }
    node = distributable_job->Distribution()->Node(GetSettings());
  }

  bool a_job_failed;
  {
    std::unique_lock<std::mutex> lock(mutex_);
    if (distributable_job) {
      notify_.wait(lock, [&]() { return available_room_[node] != 0; });
      --available_room_[node];
    }
    a_job_failed = !job_error_.empty();
    if (a_job_failed) {
      if (distributable_job) ++available_room_[node];
    } else {
      pending_jobs_.emplace(job_id, PendingJob{std::move(finish_callback), description, node,
                                               distributable_job != nullptr});
    }
  }
  // After a failure, no new jobs are started. Finish() waits for the running jobs and throws.
  if (a_job_failed) {
    Finish();
    return;
  }

  if (node == 0) {
    local_scheduler_.Run(std::move(job), [this, job_id](std::unique_ptr<JobResult> result) {
      StoreResult(job_id, std::move(result));
    });
  } else {
    try {
      aocommon::SerialOStream stream;
      SerializeJob(*job, stream);
      job.reset();
      Logger::Info << "Sending " + description + " job " + std::to_string(job_id) + " to node " +
                          std::to_string(node) + " (size: " + std::to_string(stream.size()) +
                          ").\n";
      transport_.Submit(node, job_id, description, stream.data(), stream.size());
    } catch (std::exception& e) {
      ReceiveFailure(job_id, e.what());
    }
  }

  std::unique_lock<std::mutex> lock(mutex_);
  ProcessReadyList(lock);
}

void RemoteScheduler::WaitForJobs() {
  std::unique_lock<std::mutex> lock(mutex_);
  ProcessReadyList(lock);
  while (!pending_jobs_.empty()) {
    notify_.wait(lock, [&]() { return !ready_list_.empty(); });
    ProcessReadyList(lock);
  }
}

void RemoteScheduler::Finish() {
  WaitForJobs();
  // All results are in, but its threads may still be busy with cleaning up.
  local_scheduler_.Finish();

  std::string error;
  {
    std::lock_guard<std::mutex> lock(mutex_);
    std::swap(error, job_error_);
  }
  if (!error.empty()) throw std::runtime_error(error);
}

void RemoteScheduler::ReceiveResult(uint32_t job_id, aocommon::UVector<unsigned char>&& data) {
  std::unique_ptr<JobResult> result;
  try {
    aocommon::SerialIStream stream(std::move(data));
    result = UnserializeJobResult(stream);
  } catch (std::exception& e) {
    ReceiveFailure(job_id, std::string("Could not read the result: ") + e.what());
    return;
  }
  StoreResult(job_id, std::move(result));
}

void RemoteScheduler::ReceiveFailure(uint32_t job_id, const std::string& error) {
  auto result = std::make_unique<FailedJobResult>();
  result->error = error.empty() ? "Unknown error" : error;
  StoreResult(job_id, std::move(result));
}

void RemoteScheduler::StoreResult(uint32_t job_id, std::unique_ptr<JobResult> result) {
  assert(result);
  std::lock_guard<std::mutex> lock(mutex_);
  const auto iterator = pending_jobs_.find(job_id);
  if (iterator == pending_jobs_.end()) return;
  PendingJob job = std::move(iterator->second);
  pending_jobs_.erase(iterator);
  if (job.uses_room) ++available_room_[job.node];
  if (!result->error.empty() && job_error_.empty()) {
    job_error_ = "The " + job.description + " job with id " + std::to_string(job_id) +
                 " failed on node " + std::to_string(job.node) + ":\n" + result->error;
  }
  ready_list_.emplace_back(std::move(job), std::move(result));
  notify_.notify_all();
}

void RemoteScheduler::ProcessReadyList(std::unique_lock<std::mutex>& lock) {
  while (!ready_list_.empty()) {
    auto [job, result] = std::move(ready_list_.back());
    ready_list_.pop_back();
    // The error of a failed job is thrown by Finish().
    if (!result->error.empty()) continue;
    lock.unlock();
    job.callback(std::move(result));
    lock.lock();
  }
}

}  // namespace wsclean
