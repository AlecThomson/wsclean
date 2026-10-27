#include "../../scheduling/threadedscheduler.h"

#include <boost/test/unit_test.hpp>

#include "../../scheduling/griddingjob.h"

namespace wsclean {

BOOST_AUTO_TEST_SUITE(job_scheduler)

BOOST_AUTO_TEST_CASE(parallel_gridding_jobs) {
  Settings settings;
  settings.threadCount = 42;
  settings.parallelGridding = 6;
  // The CPUs that each gridder gets, as the schedulers and MSGridderManager
  // divide them: each job gets one slot, which a batched job divides over its
  // gridders.
  const auto cpus_per_gridder = [&](GriddingJob::Operation operation, size_t n_facets) {
    const size_t n_jobs = NParallelGriddingJobs(settings, operation, n_facets);
    const Resources slot = Resources(settings.threadCount, 0).GetPart(n_jobs);
    const size_t n_gridders =
        IsGriddingBatched(settings, operation) ? NParallelGridders(settings, n_facets) : 1;
    // All jobs together never use more than all threads, apart from rounding
    // up by Resources::GetPart().
    BOOST_CHECK_LE(n_jobs * slot.GetPart(n_gridders).NCpus() * n_gridders,
                   settings.threadCount + n_jobs * n_gridders);
    return slot.GetPart(n_gridders).NCpus();
  };

  // Without shared reads or writes, facets are gridded separately: one job
  // per parallel gridder.
  BOOST_CHECK(!IsGriddingBatched(settings, GriddingJob::Invert));
  BOOST_CHECK_EQUAL(NParallelGriddingJobs(settings, GriddingJob::Invert, 10), 6u);
  BOOST_CHECK_EQUAL(cpus_per_gridder(GriddingJob::Invert, 10), 7u);

  // Shared writes only batch predicts, shared reads only inverts.
  settings.shared_facet_writes = true;
  BOOST_CHECK(!IsGriddingBatched(settings, GriddingJob::Invert));
  BOOST_CHECK(IsGriddingBatched(settings, GriddingJob::Predict));
  settings.shared_facet_writes = false;

  // With shared reads, a job grids its facets in parallel and uses
  // proportionally fewer, larger slots.
  settings.shared_facet_reads = true;
  BOOST_CHECK(IsGriddingBatched(settings, GriddingJob::Invert));
  BOOST_CHECK(!IsGriddingBatched(settings, GriddingJob::Predict));
  // More facets than parallel gridders: one job runs 6 gridders.
  BOOST_CHECK_EQUAL(NParallelGridders(settings, 10), 6u);
  BOOST_CHECK_EQUAL(NParallelGriddingJobs(settings, GriddingJob::Invert, 10), 1u);
  BOOST_CHECK_EQUAL(cpus_per_gridder(GriddingJob::Invert, 10), 7u);
  // 2 facets: 3 jobs of 2 gridders.
  BOOST_CHECK_EQUAL(NParallelGridders(settings, 2), 2u);
  BOOST_CHECK_EQUAL(NParallelGriddingJobs(settings, GriddingJob::Invert, 2), 3u);
  BOOST_CHECK_EQUAL(cpus_per_gridder(GriddingJob::Invert, 2), 7u);
  // 4 facets: one job with all threads, divided over 4 gridders.
  BOOST_CHECK_EQUAL(NParallelGriddingJobs(settings, GriddingJob::Invert, 4), 1u);
  BOOST_CHECK_EQUAL(cpus_per_gridder(GriddingJob::Invert, 4), 11u);
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace wsclean
