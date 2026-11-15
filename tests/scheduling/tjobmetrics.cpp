#include "../../scheduling/jobmetrics.h"

#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <boost/test/unit_test.hpp>

#include "../../scheduling/localjob.h"

namespace wsclean {

namespace {

class NamedTestJob final : public LocalJob {
 public:
  using Result = EmptyJobResult;

  explicit NamedTestJob(std::string type) : type_(std::move(type)) {}

  std::unique_ptr<JobResult> Run(JobContext&) override {
    return std::make_unique<EmptyJobResult>();
  }

  std::string Description() const override { return type_; }

 private:
  std::string type_;
};

// Let a job of the given type 'finish' with the given (start, end) timings.
void Finish(JobMetrics& metrics, const std::string& type,
            const std::vector<std::pair<int64_t, int64_t>>& timings) {
  JobMetrics::Callback callback =
      metrics.Track(NamedTestJob(type), [](std::unique_ptr<JobResult>) {});
  auto result = std::make_unique<EmptyJobResult>();
  for (const auto& [start, end] : timings) result->run_timings.push_back(JobRunTiming{start, end});
  callback(std::move(result));
}

}  // namespace

BOOST_AUTO_TEST_SUITE(job_metrics)

BOOST_AUTO_TEST_CASE(statistics_per_type) {
  JobMetrics metrics;
  // Two overlapping invert jobs, of which one ran in two parts, and one deconvolution job. Times
  // are in microseconds.
  Finish(metrics, "invert", {{0, 2'000'000}});
  Finish(metrics, "invert", {{1'000'000, 3'000'000}, {5'000'000, 6'000'000}});
  Finish(metrics, "deconvolution", {{7'000'000, 7'500'000}});

  const std::vector<JobTypeStatistics> statistics = metrics.Statistics();
  BOOST_REQUIRE_EQUAL(statistics.size(), 2u);
  // Ordered by decreasing wall time.
  const JobTypeStatistics& invert = statistics[0];
  BOOST_CHECK_EQUAL(invert.type, "invert");
  BOOST_CHECK_EQUAL(invert.n_jobs, 2u);
  // Union of [0, 3] and [5, 6].
  BOOST_CHECK_CLOSE(invert.wall_time, 4.0, 1e-9);
  BOOST_CHECK_CLOSE(invert.total_run_time, 5.0, 1e-9);
  // The second job, from its first start to its last end.
  BOOST_CHECK_CLOSE(invert.longest_job, 5.0, 1e-9);

  BOOST_CHECK_EQUAL(statistics[1].type, "deconvolution");
  BOOST_CHECK_EQUAL(statistics[1].n_jobs, 1u);
  BOOST_CHECK_CLOSE(statistics[1].wall_time, 0.5, 1e-9);
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace wsclean
