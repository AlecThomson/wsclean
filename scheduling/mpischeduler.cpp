#include "mpischeduler.h"

#include <algorithm>
#include <cassert>
#include <memory>
#include <stdexcept>
#include <string>

#include "job.h"
#include "jobserialization.h"

#include "../main/settings.h"

#include "../distributed/jobmessage.h"
#include "../distributed/mpibig.h"

#include <aocommon/logger.h>
#include <aocommon/io/serialostream.h>
#include <aocommon/io/serialistream.h>

#include <mpi.h>

using aocommon::Logger;

namespace wsclean {

namespace {
constexpr int kMainNode = 0;
constexpr int kTag = 0;
// If true, the local scheduler passes results and errors on to this scheduler, see
// ThreadedScheduler().
constexpr bool kForwardResults = true;
}  // namespace

MPIScheduler::MPIScheduler(const Settings& settings)
    : JobScheduler(settings),
      local_scheduler_(settings.parallel_gridding, settings, kForwardResults) {
  int world_size;
  MPI_Comm_size(MPI_COMM_WORLD, &world_size);

  // Set enough room for one pre-emptive send over and above what a node is
  // capable of processing in parallel.
  room_per_node_ = settings.parallel_gridding + 1;
  available_room_.assign(world_size, room_per_node_);
  node_is_sending_.assign(world_size, false);
  if (!settings.master_does_work) {
    available_room_[0] = 0;
  }
  local_scheduler_.SetWriterLockManager(*this);
  // Jobs for the main node run through the local scheduler; its gridding code
  // must store its images in the caches that WSClean reads from.
  local_scheduler_.ShareImageCacheRegistry(*this);

  // Add 1 as we want 1 thread per MPI node and won't be making use of the
  // current/main thread.
  send_thread_pool_.SetNThreads(GetSettings().n_mpi_nodes + 1);
  send_thread_pool_.StartParallelExecution([&](size_t) {
    std::function<void()> operation;
    while (send_task_queue_.Pop(operation)) {
      operation();
    }
  });
}

void MPIScheduler::RunJob(std::unique_ptr<Job> job, JobCallback finish_callback) {
  bool a_job_failed;
  {
    std::lock_guard<std::mutex> lock(mutex_);
    a_job_failed = !job_error_.empty();
  }
  // After a failure, no new jobs are started. Finish() lets the running jobs
  // complete, so that their results are stored, and then throws.
  if (a_job_failed) Finish();
  if (!is_running_) {
    is_finishing_ = false;
    if (available_room_.size() > 1) receive_thread_ = std::thread([&]() { ReceiveLoop(); });
    is_running_ = true;
  }
  const size_t node = GetNode(*job, std::move(finish_callback));
  // Use shared_ptr to work around std::function restriction on moveable types.
  // With C++23 this can become std::move_only_function instead.
  auto shared_job = std::make_shared<std::unique_ptr<Job>>(std::move(job));
  {
    std::unique_lock<std::mutex> lock(mutex_);
    while (node_is_sending_[node] == true) {
      notify_.wait(lock);
    }
    node_is_sending_[node] = true;
    send_task_queue_.Emplace([=, this]() {
      SendToNode(node, std::move(*shared_job));
      node_is_sending_[node] = false;
      notify_.notify_all();
    });
  }

  std::lock_guard<std::mutex> lock(mutex_);
  ProcessReadyList_UNSYNCHRONIZED();
}

void MPIScheduler::ThrowIfAJobFailed() {
  std::string error;
  {
    std::lock_guard<std::mutex> lock(mutex_);
    std::swap(error, job_error_);
  }
  if (!error.empty()) throw std::runtime_error(error);
}

void MPIScheduler::Finish() {
  if (is_running_) {
    // Subtract 1 as the current/main thread never waits for jobs so won't be
    // registered as idling.
    send_task_queue_.WaitForIdle(send_thread_pool_.NThreads() - 1);

    Logger::Debug << "Finishing scheduler.\n";
    local_scheduler_.Finish();
    {
      std::unique_lock<std::mutex> lock(mutex_);
      is_finishing_ = true;
      notify_.notify_all();
    }

    // As long as workers are running jobs, wait and keep processing
    // the ready list
    Logger::Debug << "Waiting for all jobs to finish processing.\n";
    {
      std::unique_lock<std::mutex> lock(mutex_);
      ProcessReadyList_UNSYNCHRONIZED();
      while (AWorkerIsRunning_UNSYNCHRONIZED()) {
        notify_.wait(lock);
        ProcessReadyList_UNSYNCHRONIZED();
      }
    }

    if (available_room_.size() > 1) receive_thread_.join();

    is_running_ = false;

    // The while loop above ignores the work thread, which might
    // be gridding on the master node. Therefore, the master thread
    // might have added an item to the ready list. Therefore,
    // the ready list should once more be processed.
    // A lock is no longer required, because all threads have stopped.
    ProcessReadyList_UNSYNCHRONIZED();
  }
  ThrowIfAJobFailed();
}

void MPIScheduler::Start(size_t n_writer_groups, size_t n_parallel_jobs) {
  {
    // Each node runs n_parallel_jobs jobs in parallel, and gets room for one
    // more; see the constructor. No jobs may be running.
    std::lock_guard<std::mutex> lock(mutex_);
    assert(!AWorkerIsRunning_UNSYNCHRONIZED());
    room_per_node_ = n_parallel_jobs + 1;
    available_room_.assign(available_room_.size(), room_per_node_);
    if (!GetSettings().master_does_work) available_room_[0] = 0;
  }

  const JobMessage message(JobMessage::Type::kStart, n_writer_groups, n_parallel_jobs);
  aocommon::SerialOStream message_stream;
  message.Serialize(message_stream);
  assert(message_stream.size() == JobMessage::kSerializedSize);

  for (size_t rank = 1; rank < available_room_.size(); ++rank) {
    assert(available_room_[rank] > 0 && available_room_[rank] == room_per_node_);
    MPI_Send(message_stream.data(), JobMessage::kSerializedSize, MPI_BYTE, rank, kTag,
             MPI_COMM_WORLD);
  }

  if (GetSettings().master_does_work) {
    local_scheduler_.Start(n_writer_groups, n_parallel_jobs);
  }
}

void MPIScheduler::SendToNode(size_t node, std::unique_ptr<Job> job) {
  const uint32_t job_id = job->unique_id;
  const std::string description = job->Description() + " job";

  if (node == 0) {
    Logger::Info << "Running " + description + " " + std::to_string(job_id) + " at main node.\n";

    local_scheduler_.Run(std::move(job),
                         [this, job_id, description](std::unique_ptr<JobResult> result) {
                           Logger::Info << "Main node has finished " + description + " " +
                                               std::to_string(job_id) + ".\n";
                           StoreResult(job_id, std::move(result), 0);
                         });
  } else {
    assert(dynamic_cast<const DistributableJob*>(job.get()));
    aocommon::SerialOStream payload_stream;
    // To use MPI_Send_Big, a uint64_t need to be reserved
    payload_stream.UInt64(0);
    SerializeJob(*job, payload_stream);

    const JobMessage message(JobMessage::Type::kJobRequest, payload_stream.size());
    aocommon::SerialOStream message_stream;
    message.Serialize(message_stream);
    assert(message_stream.size() == JobMessage::kSerializedSize);

    Logger::Info << "Sending " + description + " " + std::to_string(job_id) + " to node " +
                        std::to_string(node) + " (size: " + std::to_string(payload_stream.size()) +
                        ").\n";
    MPI_Send(message_stream.data(), message_stream.size(), MPI_BYTE, node, 0, MPI_COMM_WORLD);
    MPI_Send_Big(payload_stream.data(), payload_stream.size(), node, 0, MPI_COMM_WORLD,
                 GetSettings().max_mpi_message_size);
  }
}

size_t MPIScheduler::GetNode(const Job& job, JobCallback&& finish_callback) {
  std::unique_lock<std::mutex> lock(mutex_);
  size_t node = 0;
  if (const auto* distributable_job = dynamic_cast<const DistributableJob*>(&job)) {
    if (!distributable_job->Distribution()) {
      throw std::logic_error("The " + job.Description() + " job has no distribution");
    }
    node = distributable_job->Distribution()->Node(GetSettings());

    // Wait until available_room_[node] becomes larger than 0.
    while (available_room_[node] <= 0) {
      notify_.wait(lock);
    }
    available_room_[node] -= 1;
    job_size_[job.unique_id] = 1;
    notify_.notify_all();  // Notify receiveLoop(). It should stop waiting.
  } else {
    // Jobs that are not distributable run on the main node, also when the
    // main node does not do gridding work, so they are not limited by the
    // room of the main node.
    job_size_[job.unique_id] = 0;
  }

  // Store the callback function.
  assert(pending_jobs_.count(job.unique_id) == 0);
  pending_jobs_.emplace(job.unique_id,
                        PendingJob{std::move(finish_callback), job.Description(), node});

  return node;
}

void MPIScheduler::ReceiveLoop() {
  std::unique_lock<std::mutex> lock(mutex_);
  while (!is_finishing_ || AWorkerIsRunning_UNSYNCHRONIZED()) {
    if (!AWorkerIsRunning_UNSYNCHRONIZED()) {
      notify_.wait(lock);
    } else {
      lock.unlock();

      JobMessage message;
      MPI_Status status;
      aocommon::UVector<unsigned char> buffer(JobMessage::kSerializedSize);
      MPI_Recv(buffer.data(), JobMessage::kSerializedSize, MPI_BYTE, MPI_ANY_SOURCE, 0,
               MPI_COMM_WORLD, &status);
      aocommon::SerialIStream stream(std::move(buffer));
      message.Unserialize(stream);

      const int node = status.MPI_SOURCE;
      switch (message.type) {
        case JobMessage::Type::kJobResult:
          ProcessJobResult(node, message.body_size);
          break;
        default:
          throw std::runtime_error("Invalid message sent by node " + std::to_string(node));
      }

      lock.lock();
    }
  }
  Logger::Info << "All worker nodes have finished their jobs.\n";
}

void MPIScheduler::ProcessReadyList_UNSYNCHRONIZED() {
  while (!ready_list_.empty()) {
    // Call the callback for this finished job
    const uint32_t job_id = ready_list_.back().first;
    std::unique_ptr<JobResult> result = std::move(ready_list_.back().second);
    ready_list_.pop_back();
    assert(result);
    PendingJob& pending_job = pending_jobs_[job_id];
    if (result->error.empty()) {
      pending_job.callback(std::move(result));
    } else if (job_error_.empty()) {
      // The error is thrown by ThrowIfAJobFailed(), from the main thread.
      job_error_ = "The " + pending_job.description + " job with id " + std::to_string(job_id) +
                   " failed on node " + std::to_string(pending_job.node) + ":\n" + result->error;
    }
    pending_jobs_.erase(job_id);
  }
}

bool MPIScheduler::AWorkerIsRunning_UNSYNCHRONIZED() {
  for (size_t i = 1; i != available_room_.size(); ++i) {
    if (available_room_[i] < room_per_node_) {
      return true;
    }
  }
  return false;
}

void MPIScheduler::ProcessJobResult(size_t node, size_t body_size) {
  aocommon::UVector<unsigned char> buffer(body_size);
  MPI_Status status;
  MPI_Recv_Big(buffer.data(), body_size, node, 0, MPI_COMM_WORLD, &status,
               GetSettings().max_mpi_message_size);
  aocommon::SerialIStream stream(std::move(buffer));
  stream.UInt64();  // storage for MPI_Recv_Big
  std::unique_ptr<JobResult> result = UnserializeJobResult(stream);
  const uint32_t job_id = result->unique_id;
  StoreResult(job_id, std::move(result), node);
}

void MPIScheduler::StoreResult(uint32_t job_id, std::unique_ptr<JobResult> result, int node) {
  assert(result);
  std::lock_guard<std::mutex> lock(mutex_);
  available_room_[node] += job_size_[job_id];
  job_size_.erase(job_id);
  ready_list_.emplace_back(job_id, std::move(result));
  notify_.notify_all();
}

}  // namespace wsclean
