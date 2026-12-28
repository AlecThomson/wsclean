#include "jobscheduler.h"

#include <numeric>
#include <mutex>
#include <system_error>
#include <vector>

#include "griddingjob.h"
#include "griddingjobresult.h"
#include "mpischeduler.h"
#include "remotescheduler.h"
#include "threadedscheduler.h"

#include "../gridding/h5solutiondata.h"
#include "../gridding/msgriddermanager.h"
#include "../main/jobs/reorderpiecejob.h"
#include "../main/settings.h"
#include "../structures/resources.h"

namespace wsclean {

JobScheduler::JobScheduler(const Settings& settings)
    : settings_(settings), solution_data_(settings), writer_lock_manager_(this) {}

JobScheduler::~JobScheduler() = default;

JobScheduler::OwnedReorderedData::~OwnedReorderedData() {
  if (keep_files_) return;  // -save-reordered: keep the directory, descriptor included.
  // Release the handle first: its HandleData removes the part files, so that
  // the directory is empty when it is removed below.
  handle_ = ReorderedHandle();
  std::error_code error;
  // Not part of the handle's file list; remove it separately.
  std::filesystem::remove(directory_ / ReorderPieceJob::kDescriptorFilename, error);
  std::filesystem::remove(directory_, error);  // Ignore errors: it may already be gone.
}

std::unique_ptr<JobScheduler> JobScheduler::Make(const Settings& settings) {
  if (settings.job_transport) {
    return std::make_unique<RemoteScheduler>(settings, *settings.job_transport);
  }
  if (settings.UseMpi()) {
#ifdef HAVE_MPI
    return std::make_unique<MPIScheduler>(settings);
#else
    throw std::runtime_error("MPI not available");
#endif
  }
  return std::make_unique<ThreadedScheduler>(0, settings);
}

Resources JobScheduler::GetResources() const {
  return Resources(settings_.thread_count,
                   GetAvailableMemory(settings_.mem_fraction, settings_.abs_mem_limit));
}

void JobScheduler::RunDirect(
    GriddingJob& job, const std::vector<size_t>& facet_indices, const Resources& resources,
    GriddingJobResult& result, std::mutex& result_mutex,
    std::function<void(std::unique_ptr<MSGridderManagerScheduler>&)> signal_last_work_has_started,
    std::unique_ptr<MSGridderManagerScheduler> scheduler) {
  assert(!facet_indices.empty());
  assert(result.facets.size() == job.facets.size());
  assert(!job.msList.empty());

  const bool is_batched_job = IsGriddingBatched(settings_, job.operation);
  const size_t n_threads = resources.NCpus();

  // Select which scheduler to use.
  // If we have been explicitely passed one then use that.
  // Alternatively try to re-use one from the cache.
  // As a last resort allocate a new one.
  std::unique_ptr<MSGridderManagerScheduler> selected_scheduler = nullptr;
  if (scheduler) {
    selected_scheduler = std::move(scheduler);
  } else if (is_batched_job) {
    {
      std::lock_guard<std::mutex> lock(scheduler_creation_mutex_);
      if (!scheduler_cache_[n_threads].empty()) {
        selected_scheduler = std::move(scheduler_cache_[n_threads].front());
        scheduler_cache_[n_threads].pop_front();
      }
    }
    if (!selected_scheduler) {
      selected_scheduler = std::make_unique<MSGridderManagerScheduler>(n_threads);
    }
  }
  MSGridderManager manager(settings_, solution_data_, *image_cache_registry_,
                           selected_scheduler.get());
  manager.InitializeMS(job);
  manager.InitializeGridders(job, facet_indices, resources, result.facets, writer_lock_manager_);
  if (job.operation == GriddingJob::Invert) {
    if (is_batched_job) {
      manager.BatchInvert([&]() {
        // NB! The signal can take ownership of the scheduler.
        std::lock_guard<std::mutex> lock(scheduler_creation_mutex_);
        if (signal_last_work_has_started) {
          signal_last_work_has_started(selected_scheduler);
        }
      });
    } else {
      manager.Invert();
    }
  } else {
    if (is_batched_job) {
      manager.BatchPredict([&]() {
        // NB! The signal can take ownership of the scheduler.
        std::lock_guard<std::mutex> lock(scheduler_creation_mutex_);
        if (signal_last_work_has_started) {
          signal_last_work_has_started(selected_scheduler);
        }
      });
    } else {
      manager.Predict();
    }
  }
  const bool store_common_info = (facet_indices.front() == 0);
  manager.ProcessResults(job, result_mutex, result, store_common_info);

  // We are done with this scheduler.
  // Place it in the cache for later re-use.
  if (selected_scheduler) {
    std::lock_guard<std::mutex> lock(scheduler_creation_mutex_);
    scheduler_cache_[n_threads].push_back(std::move(selected_scheduler));
  }
}

}  // namespace wsclean
