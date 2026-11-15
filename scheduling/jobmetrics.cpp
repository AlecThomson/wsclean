#include "jobmetrics.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <map>
#include <string>
#include <utility>

#include <aocommon/logger.h>

namespace wsclean {

namespace {

double ToSeconds(int64_t microseconds) { return static_cast<double>(microseconds) * 1e-6; }

// The total time in which at least one of the intervals is running, counting overlaps once.
int64_t WallTime(std::vector<std::pair<int64_t, int64_t>> intervals) {
  std::sort(intervals.begin(), intervals.end());
  int64_t total = 0;
  int64_t current_start = 0;
  int64_t current_end = 0;
  bool has_current = false;
  for (const auto& [start, end] : intervals) {
    if (has_current && start <= current_end) {
      current_end = std::max(current_end, end);
    } else {
      if (has_current) total += current_end - current_start;
      current_start = start;
      current_end = end;
      has_current = true;
    }
  }
  if (has_current) total += current_end - current_start;
  return total;
}

// Seconds with three decimals, e.g. "12.345".
std::string FormatSeconds(double seconds) {
  const int64_t milliseconds = std::llround(seconds * 1000.0);
  const std::string fraction = std::to_string(milliseconds % 1000);
  return std::to_string(milliseconds / 1000) + "." + std::string(3 - fraction.size(), '0') +
         fraction;
}

// Left align text in a column of the given width.
std::string AlignLeft(const std::string& text, size_t width) {
  return text + std::string(width > text.size() ? width - text.size() : 0, ' ');
}

// Right align text in a column of the given width.
std::string AlignRight(const std::string& text, size_t width) {
  return std::string(width > text.size() ? width - text.size() : 0, ' ') + text;
}

}  // namespace

int64_t JobClockNow() {
  return std::chrono::duration_cast<std::chrono::microseconds>(
             std::chrono::system_clock::now().time_since_epoch())
      .count();
}

JobMetrics::JobMetrics() : start_time_(JobClockNow()) {}

JobMetrics::Callback JobMetrics::Track(const Job& job, Callback callback) {
  return [this, type = job.Description(),
          callback = std::move(callback)](std::unique_ptr<JobResult> result) {
    // A job that failed may have no result.
    if (result) {
      std::lock_guard<std::mutex> lock(mutex_);
      jobs_.push_back(JobRecord{type, result->run_timings});
    }
    callback(std::move(result));
  };
}

size_t JobMetrics::BeginPeriod(std::string name) {
  std::lock_guard<std::mutex> lock(mutex_);
  periods_.push_back(Period{std::move(name), JobClockNow(), jobs_.size()});
  return periods_.size() - 1;
}

std::vector<JobTypeStatistics> JobMetrics::Statistics(std::optional<size_t> period) const {
  struct Accumulator {
    JobTypeStatistics statistics;
    std::vector<std::pair<int64_t, int64_t>> intervals;
  };
  std::map<std::string, Accumulator> per_type;
  {
    std::lock_guard<std::mutex> lock(mutex_);
    size_t first_job = 0;
    size_t end_job = jobs_.size();
    if (period) {
      first_job = periods_[*period].first_job;
      if (*period + 1 < periods_.size()) end_job = periods_[*period + 1].first_job;
    }
    for (size_t index = first_job; index != end_job; ++index) {
      const JobRecord& record = jobs_[index];
      if (record.runs.empty()) continue;
      Accumulator& accumulator = per_type[record.type];
      JobTypeStatistics& statistics = accumulator.statistics;
      statistics.type = record.type;
      ++statistics.n_jobs;
      int64_t first_start = record.runs.front().start;
      int64_t last_end = record.runs.front().end;
      for (const JobRunTiming& run : record.runs) {
        accumulator.intervals.emplace_back(run.start, run.end);
        statistics.total_run_time += ToSeconds(run.end - run.start);
        first_start = std::min(first_start, run.start);
        last_end = std::max(last_end, run.end);
      }
      statistics.longest_job = std::max(statistics.longest_job, ToSeconds(last_end - first_start));
    }
  }

  std::vector<JobTypeStatistics> result;
  for (auto& [type, accumulator] : per_type) {
    accumulator.statistics.wall_time = ToSeconds(WallTime(std::move(accumulator.intervals)));
    result.push_back(accumulator.statistics);
  }
  std::sort(result.begin(), result.end(),
            [](const JobTypeStatistics& a, const JobTypeStatistics& b) {
              return a.wall_time > b.wall_time || (a.wall_time == b.wall_time && a.type < b.type);
            });
  return result;
}

void JobMetrics::LogStatistics(std::optional<size_t> period) const {
  if (period && !aocommon::Logger::IsVerbose()) return;
  const std::vector<JobTypeStatistics> statistics = Statistics(period);
  if (statistics.empty()) return;
  std::string title = "the whole run";
  int64_t start = start_time_;
  int64_t end = JobClockNow();
  if (period) {
    std::lock_guard<std::mutex> lock(mutex_);
    title = periods_[*period].name;
    start = periods_[*period].start;
    if (*period + 1 < periods_.size()) end = periods_[*period + 1].start;
  }
  const double wall_time = ToSeconds(end - start);

  size_t type_width = std::string("job type").size();
  for (const JobTypeStatistics& s : statistics) type_width = std::max(type_width, s.type.size());
  std::string table = "Job timings of " + title + " (wall time " + FormatSeconds(wall_time) +
                      " s):\n  " + AlignLeft("job type", type_width) + AlignRight("jobs", 6) +
                      AlignRight("wall (s)", 11) + AlignRight("total run (s)", 15) +
                      AlignRight("longest (s)", 13) + "\n";
  for (const JobTypeStatistics& s : statistics) {
    table += "  " + AlignLeft(s.type, type_width) + AlignRight(std::to_string(s.n_jobs), 6) +
             AlignRight(FormatSeconds(s.wall_time), 11) +
             AlignRight(FormatSeconds(s.total_run_time), 15) +
             AlignRight(FormatSeconds(s.longest_job), 13) + "\n";
  }
  table +=
      "  wall: wall-clock time in which at least one job of the type ran; total run: the run\n"
      "  times of the jobs added up; longest: the run time of the longest job.\n";
  if (period) {
    aocommon::Logger::Debug << table;
  } else {
    aocommon::Logger::Info << table;
  }
}

}  // namespace wsclean
