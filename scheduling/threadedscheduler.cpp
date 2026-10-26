#include "threadedscheduler.h"
#include "../gridding/msgridder.h"
#include "../gridding/msgriddermanager.h"

#include "../main/settings.h"

#include <aocommon/logger.h>

#include <string>

using aocommon::Logger;

namespace wsclean {

ThreadedScheduler::ThreadedScheduler(size_t num_parallel_jobs, const Settings& settings)
    : JobScheduler{settings} {
  Start(0, num_parallel_jobs);
}

ThreadedScheduler::~ThreadedScheduler() {
  try {
    Finish();
  } catch (std::exception& e) {
    // Normally, the user of the ThreadedScheduler calls Finish(), which
    // rethrows any exception caught in a thread.
    // We are in a destructor, so all that can be done is report the error.
    using namespace std::string_literals;
    Logger::Error << "Exception caught during destruction of ThreadedScheduler:\n"s + e.what() +
                         '\n';
  }
  FinishJobQueue();
}

void ThreadedScheduler::FinishJobQueue() {
  job_queue_->Finish();  // Make all threads exit.
  for (std::thread& thread : thread_list_) thread.join();
}

void ThreadedScheduler::Run(GriddingJob&& job,
                            std::function<void(GriddingJobResult&)> finish_callback) {
  const std::size_t job_id = job.unique_id;
  const std::size_t facet_count = job.facets.size();
  JobData* job_data;

  // Add an entry in job_data_map_ for the job.
  {
    std::lock_guard<std::mutex> lock(mutex_);
    assert(job_data_map_.count(job_id) == 0);
    job_data = &job_data_map_[job_id];
  }
  job_data->job = std::move(job);
  job_data->result.facets.resize(facet_count);
  job_data->callback = std::move(finish_callback);

  const bool batch_invert =
      GetSettings().shared_facet_reads && job.operation == GriddingJob::Invert;
  const bool batch_predict =
      (GetSettings().shared_facet_reads || GetSettings().shared_facet_writes) &&
      job.operation == GriddingJob::Predict;
  if (!batch_invert && !batch_predict) {
    // Queue a job for each facet.
    for (std::size_t facet_index = 0; facet_index < facet_count; ++facet_index) {
      job_queue_->Emplace(job_id, std::vector<size_t>{facet_index});
    }
  } else {
    assert(facet_count > 1);
    // Set the amount of parallel gridders for this job
    job_data->job.num_parallel_gridders_ =
        std::min(GetSettings().parallelGridding, std::max(facet_count, size_t{1}));

    // The whole facet group is queued as a single job, which splits the
    // resources between facets internally.
    job_data->job.lock_excess_scheduler_jobs_ = std::make_shared<CompletionSignal>();
    std::vector<size_t> facet_indexes(facet_count);
    std::iota(facet_indexes.begin(), facet_indexes.end(), 0);
    assert(!facet_indexes.empty());
    job_queue_->Emplace(job_id, facet_indexes);
  }

  ProcessReadyList();
}

bool ThreadedScheduler::TryStealJob(std::shared_ptr<CompletionSignal>& parent_job_completion_signal,
                                    std::shared_ptr<CompletionSignal>& signal_stolen_job_completion,
                                    std::unique_ptr<MSGridderManagerScheduler>& scheduler,
                                    size_t n_work_size) {
  std::lock_guard<std::mutex> lock(mutex_);

  assert(n_work_size > 1);
  Logger::Debug << "[JobSteal] Attempting to steal.\n";

  // Parent has finished in the meantime, return.
  if (!parent_job_completion_signal) return false;

  std::pair<size_t, std::vector<size_t>> facet_job;
  // We aren't just taking the worker task but also all the "Wait" tasks
  // associated with it as well. Grab them all in one go.
  if (job_queue_->TryPop(facet_job)) {
    const size_t& job_id = facet_job.first;
    const std::vector<size_t>& facet_indexes = facet_job.second;
    JobData& job_data = job_data_map_[job_id];

    Logger::Debug << "[JobSteal] Success.\n";
    job_data.job.lock_excess_scheduler_jobs_ = parent_job_completion_signal;
    parent_job_completion_signal.reset();
    signal_stolen_job_completion = job_data.job.lock_excess_scheduler_jobs_;
    std::thread([&, facet_indexes, job_id, scheduler = std::move(scheduler)]() mutable {
      ProcessJob(job_id, facet_indexes, job_data, job_data.job.lock_excess_scheduler_jobs_,
                 std::move(scheduler));
    }).detach();
    return true;
  }
  Logger::Debug << "[JobSteal] Failed to steal, no jobs available.\n";
  return false;
}

void ThreadedScheduler::ProcessJob(size_t job_id, const std::vector<size_t>& facet_indexes,
                                   JobData& job_data,
                                   std::shared_ptr<CompletionSignal>& signal_job_completion,
                                   std::unique_ptr<MSGridderManagerScheduler> scheduler) {
  const size_t job_size = job_data.job.num_parallel_gridders_;

  // If we steal a job the stolen job will set this signal and notify with it
  // when it reaches completion.
  std::shared_ptr<CompletionSignal> signal_stolen_job_completion = nullptr;
  try {
    assert(!facet_indexes.empty());
    // As the gridder manager will potentially be running/managing N parallel
    // gridding tasks internally instead of just a single one it is necessary
    // to allocate it the appropriate resources for all N tasks.
    Resources job_resources = resources_per_job_.GetCombined(job_size);
    RunDirect(
        job_data.job, facet_indexes, job_resources, job_data.result, job_data.result_mutex,
        [&](std::unique_ptr<MSGridderManagerScheduler>& parent_scheduler) {
          TryStealJob(signal_job_completion, signal_stolen_job_completion, parent_scheduler,
                      thread_list_.size());
        },
        std::move(scheduler));
  } catch (std::exception&) {
    std::lock_guard<std::mutex> lock(mutex_);
    latest_exception_ = std::current_exception();
  }

  // Prevent further stealing from this point.
  // Otherwise we can have a race on ready_list_
  std::shared_ptr<CompletionSignal> local_signal_job_completion;
  {
    std::lock_guard<std::mutex> lock(mutex_);
    if (signal_stolen_job_completion) {
      assert(!signal_job_completion);
    }
    if (signal_job_completion) {
      local_signal_job_completion = signal_job_completion;
      signal_job_completion.reset();
    }
  }

  // Extract the new value from task_data.finished_facet_count directly.
  // When extracting the new value later, another thread may also have
  // incremented the atomic value in the mean time, and multiple threads
  // will think they have processed the last facet.
  bool process = false;
  {
    std::lock_guard<std::mutex> result_lock(job_data.result_mutex);
    job_data.finished_facet_count += facet_indexes.size();
    process = (job_data.finished_facet_count == job_data.job.facets.size());
  }
  if (process) {
    if (GetSettings().UseMpi()) {
      // Execute callback immediately, from the processing thread.
      // The MPIScheduler stores the result at the main node.
      // The MPIWorkerScheduler sends the result to the main node.
      job_data.callback(job_data.result);
      std::lock_guard<std::mutex> lock(mutex_);
      job_data_map_.erase(job_id);
    } else {
      // Store the job id and execute the callback on the main thread.
      std::lock_guard<std::mutex> lock(mutex_);
      ready_list_.emplace_back(job_id);
    }
  }

  // Avoid completing until stolen job is also done
  // 1. To keep thread accounting accurate
  // 2. To avoid a race condition on ready_list_
  if (signal_stolen_job_completion) {
    Logger::Debug << "[ProcessJob] Wait for stolen job.\n";
    signal_stolen_job_completion->WaitForCompletion();
    Logger::Debug << "[ProcessJob] Done waiting for stolen job.\n";
  } else {
    std::lock_guard<std::mutex> lock(mutex_);
    // Prevent race on ready_list_ by only signalling after processing the ready_list_
    // This race would occur inside Finish() if we have a stolen job.
    if (local_signal_job_completion) {
      local_signal_job_completion->SignalCompletion();
    }
  }
}

void ThreadedScheduler::ProcessQueue() {
  std::pair<size_t, std::vector<size_t>> facet_job_pair;
  while (job_queue_->Pop(facet_job_pair)) {
    const size_t job_id = facet_job_pair.first;
    const std::vector<size_t>& facet_indexes = facet_job_pair.second;
    JobData* job_data;
    {
      std::lock_guard<std::mutex> lock(mutex_);
      job_data = &job_data_map_[job_id];
    }
    std::shared_ptr<CompletionSignal>& signal_job_completion =
        job_data->job.lock_excess_scheduler_jobs_;
    ProcessJob(job_id, facet_indexes, *job_data, signal_job_completion);
  }
}

void ThreadedScheduler::Start(size_t num_writer_groups, size_t num_parallel_jobs) {
  assert(ready_list_.empty());
  if (writer_group_locks_.size() < num_writer_groups) {
    writer_group_locks_ = std::vector<std::mutex>(num_writer_groups);
  }

  // Reset the job queue and resources to the new work size.
  if (num_parallel_jobs_ != num_parallel_jobs) {
    num_parallel_jobs_ = num_parallel_jobs;
    resources_per_job_ = GetResources().GetPart(num_parallel_jobs);
    Logger::Debug << "[ThreadedScheduler] Using " + std::to_string(num_parallel_jobs) +
                         " workers with " + std::to_string(resources_per_job_.NCpus()) +
                         " threads per worker.\n";
    if (job_queue_) {
      FinishJobQueue();
      thread_list_.clear();
    }
    job_queue_ = std::make_shared<JobQueueType>(num_parallel_jobs_);
    for (size_t i = 0; i < num_parallel_jobs_; ++i) {
      thread_list_.emplace_back(&ThreadedScheduler::ProcessQueue, this);
    }
  }
}

std::unique_ptr<JobScheduler::WriterLock> ThreadedScheduler::GetLock(size_t writer_group_index) {
  assert(writer_group_index < writer_group_locks_.size());
  return std::make_unique<ThreadedWriterLock>(*this, writer_group_index);
}

void ThreadedScheduler::Finish() {
  job_queue_->WaitForIdle(GetSettings().parallelGridding);

  ProcessReadyList();
}

void ThreadedScheduler::ProcessReadyList() {
  std::vector<std::size_t> local_ready_list;
  std::exception_ptr local_exception;

  // Move the ready_list_ and latest_exception_ to local variables so we can
  // release the lock while the callbacks run / while throwing the exception.
  {
    std::lock_guard<std::mutex> lock{mutex_};

    local_ready_list = std::move(ready_list_);
    ready_list_.clear();

    local_exception = std::move(latest_exception_);
    latest_exception_ = std::exception_ptr();
  }

  // Check for exceptions before calling callbacks, since results
  // are typically invalid when an exception occurred.
  if (local_exception) std::rethrow_exception(local_exception);

  // Call callbacks for any finished jobs
  for (std::size_t job_id : local_ready_list) {
    JobData* job_data;
    {
      std::lock_guard<std::mutex> lock{mutex_};
      job_data = &job_data_map_.find(job_id)->second;
    }
    job_data->callback(job_data->result);
  }

  // Remove the finished jobs from job_data_map_.
  if (!local_ready_list.empty()) {
    std::lock_guard<std::mutex> lock{mutex_};
    for (std::size_t job_id : local_ready_list) {
      job_data_map_.erase(job_id);
    }
  }
}

}  // namespace wsclean
