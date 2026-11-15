#ifndef SCHEDULING_JOB_METRICS_H_
#define SCHEDULING_JOB_METRICS_H_

#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <vector>

#include "job.h"

namespace wsclean {

// Statistics of the jobs of one type, see JobMetrics::Statistics().
struct JobTypeStatistics {
  std::string type;
  size_t n_jobs = 0;
  // Wall-clock time in which at least one job of this type was running.
  double wall_time = 0.0;
  // Sum of the run times of the jobs (of all their parts).
  double total_run_time = 0.0;
  // Maximum time from the start of a job to the end of its last part.
  double longest_job = 0.0;
};

/**
 * Collects the timings of all jobs that are run through the job schedulers it is attached to (see
 * JobScheduler::SetMetrics()), and logs statistics of them per job type. Thread safe.
 *
 * A run can be divided into consecutive periods, such as "major cycle 3". A job belongs to the
 * period in which it finished.
 */
class JobMetrics {
 public:
  using Callback = std::function<void(std::unique_ptr<JobResult>)>;

  JobMetrics();

  /**
   * Registers a job that is submitted to a scheduler. Returns a callback that records the timings
   * of the job when it has finished, and then calls callback.
   */
  Callback Track(const Job& job, Callback callback);

  /**
   * Starts a new period with the given name, which ends where the next one starts.
   * @returns The index of the new period.
   */
  size_t BeginPeriod(std::string name);

  /**
   * Returns the statistics per job type, ordered by decreasing wall time.
   * @param period If set, only includes the jobs of this period.
   */
  std::vector<JobTypeStatistics> Statistics(std::optional<size_t> period = std::nullopt) const;

  /**
   * Logs a table with the statistics per job type.
   * @param period If set, the table only includes the jobs of this period and is only logged in
   * verbose mode. Otherwise, it covers the whole run.
   */
  void LogStatistics(std::optional<size_t> period = std::nullopt) const;

 private:
  struct JobRecord {
    std::string type;
    std::vector<JobRunTiming> runs;
  };

  struct Period {
    std::string name;
    int64_t start;
    // The index in jobs_ of the first job of the period.
    size_t first_job;
  };

  mutable std::mutex mutex_;
  int64_t start_time_;
  // The finished jobs, in the order in which they finished.
  std::vector<JobRecord> jobs_;
  std::vector<Period> periods_;
};

}  // namespace wsclean

#endif
