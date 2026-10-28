#include "../../scheduling/threadedscheduler.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <memory>
#include <mutex>
#include <set>
#include <stdexcept>
#include <thread>
#include <vector>

#include <aocommon/io/serialistream.h>
#include <aocommon/io/serialostream.h>

#include <boost/test/unit_test.hpp>

#include "../../scheduling/griddingjob.h"
#include "../../scheduling/jobserialization.h"

namespace wsclean {

namespace {
struct MockJobResult final : public JobResult {
  void Serialize(aocommon::SerialOStream& stream) const override {}
  void Unserialize(aocommon::SerialIStream& stream) override {}

  int output = 0;
  size_t n_cpus = 0;
  std::thread::id thread_id;
};

// Records how many jobs run at the same time, and how many CPUs they use.
struct ConcurrencyMonitor {
  void Start(size_t n_cpus) {
    std::lock_guard<std::mutex> lock(mutex);
    ++n_running;
    n_cpus_in_use += n_cpus;
    max_running = std::max(max_running, n_running);
    max_cpus_in_use = std::max(max_cpus_in_use, n_cpus_in_use);
  }
  void Stop(size_t n_cpus) {
    std::lock_guard<std::mutex> lock(mutex);
    --n_running;
    n_cpus_in_use -= n_cpus;
  }

  std::mutex mutex;
  size_t n_running = 0;
  size_t n_cpus_in_use = 0;
  size_t max_running = 0;
  size_t max_cpus_in_use = 0;
};

// A job that is not a gridding job, to test the generic job handling.
class MockJob final : public Job {
 public:
  using Result = MockJobResult;

  explicit MockJob(int input, bool fail = false, ConcurrencyMonitor* monitor = nullptr)
      : input_(input), fail_(fail), monitor_(monitor) {}

  std::unique_ptr<JobResult> Run(JobContext& context) override {
    if (fail_) throw std::runtime_error("Mock job failed");
    const size_t n_cpus = context.resources.NCpus();
    if (monitor_) {
      // Keep the job busy for a while, so that jobs overlap.
      monitor_->Start(n_cpus);
      std::this_thread::sleep_for(std::chrono::milliseconds(20));
      monitor_->Stop(n_cpus);
    }
    auto result = std::make_unique<MockJobResult>();
    result->output = input_ * 2;
    result->n_cpus = n_cpus;
    result->thread_id = std::this_thread::get_id();
    return result;
  }

 private:
  int input_;
  bool fail_;
  ConcurrencyMonitor* monitor_;
};
}  // namespace

BOOST_AUTO_TEST_SUITE(job_scheduler)

BOOST_AUTO_TEST_CASE(run_job) {
  const Settings settings;
  ThreadedScheduler scheduler(1, settings);
  int output = 0;
  std::thread::id job_thread;
  uint32_t unique_id = Job::kUnassignedId;
  const std::thread::id main_thread = std::this_thread::get_id();
  scheduler.Run(MockJob(21), [&](MockJobResult& result) {
    output = result.output;
    job_thread = result.thread_id;
    unique_id = result.unique_id;
    // Callbacks run in the thread of the caller.
    BOOST_CHECK(std::this_thread::get_id() == main_thread);
  });
  scheduler.Finish();
  BOOST_CHECK_EQUAL(output, 42);
  // The job itself runs in a thread of the scheduler.
  BOOST_CHECK(job_thread != std::this_thread::get_id());
  BOOST_CHECK_NE(unique_id, Job::kUnassignedId);
}

BOOST_AUTO_TEST_CASE(run_jobs_in_parallel) {
  constexpr size_t kNJobs = 16;
  Settings settings;
  settings.parallelGridding = 4;
  ThreadedScheduler scheduler(4, settings);
  std::vector<int> outputs(kNJobs, 0);
  std::set<uint32_t> ids;
  for (size_t i = 0; i != kNJobs; ++i) {
    scheduler.Run(MockJob(i), [&, i](MockJobResult& result) {
      outputs[i] = result.output;
      ids.insert(result.unique_id);
    });
  }
  scheduler.Finish();
  for (size_t i = 0; i != kNJobs; ++i) BOOST_CHECK_EQUAL(outputs[i], int(i * 2));
  // Every job got its own id.
  BOOST_CHECK_EQUAL(ids.size(), kNJobs);
  BOOST_CHECK(ids.count(Job::kUnassignedId) == 0);
}

BOOST_AUTO_TEST_CASE(no_oversubscription) {
  // For several numbers of parallel jobs, as set with Start(),
  // the jobs that run at the same time never use more than all threads.
  // Mock jobs do not steal jobs, so no more jobs than slots run at the same
  // time. A batched gridding job that steals a job shares its worker pool with
  // it, so a node may then run more jobs than it has slots.
  constexpr size_t kNThreads = 8;
  constexpr size_t kNJobs = 16;
  Settings settings;
  settings.threadCount = kNThreads;
  settings.parallelGridding = 4;
  ThreadedScheduler scheduler(4, settings);
  for (const size_t n_parallel_jobs : {4, 1, 2}) {
    scheduler.Start(0, n_parallel_jobs);
    ConcurrencyMonitor monitor;
    for (size_t i = 0; i != kNJobs; ++i) {
      scheduler.Run(MockJob(i, false, &monitor), [](MockJobResult&) {});
    }
    scheduler.Finish();
    BOOST_CHECK_LE(monitor.max_running, n_parallel_jobs);
    BOOST_CHECK_LE(monitor.max_cpus_in_use, kNThreads);
  }
}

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

BOOST_AUTO_TEST_CASE(failing_job) {
  const Settings settings;
  ThreadedScheduler scheduler(1, settings);
  bool callback_called = false;
  scheduler.Run(MockJob(1, true), [&](MockJobResult&) { callback_called = true; });
  BOOST_CHECK_THROW(scheduler.Finish(), std::runtime_error);
  BOOST_CHECK(!callback_called);

  // The scheduler can still run jobs afterwards.
  int output = 0;
  scheduler.Run(MockJob(5), [&](MockJobResult& result) { output = result.output; });
  scheduler.Finish();
  BOOST_CHECK_EQUAL(output, 10);
}

BOOST_AUTO_TEST_CASE(ids_are_unique_during_the_run) {
  const Settings settings;
  uint32_t first_id = 0;
  {
    ThreadedScheduler scheduler(1, settings);
    scheduler.Run(MockJob(1), [&](MockJobResult& result) { first_id = result.unique_id; });
    scheduler.Finish();
  }
  // A new scheduler, as one is made for each interval, continues the ids.
  ThreadedScheduler scheduler(1, settings);
  uint32_t second_id = 0;
  scheduler.Run(MockJob(1), [&](MockJobResult& result) { second_id = result.unique_id; });
  scheduler.Finish();
  BOOST_CHECK_GT(second_id, first_id);
}

BOOST_AUTO_TEST_CASE(placement_per_node) {
  Settings settings;
  settings.channelsOut = 5;
  settings.nMpiNodes = 4;
  settings.channelToNode = {2, 1, 2, 1, 3};
  const std::vector<NodeChannels> per_node = JobPlacement::PerNode(settings);
  // Node 0 has no channels, so it is left out.
  BOOST_REQUIRE_EQUAL(per_node.size(), 3u);
  BOOST_CHECK_EQUAL(per_node[0].placement.Node(), 1u);
  BOOST_CHECK(per_node[0].channels == std::vector<size_t>({1, 3}));
  BOOST_CHECK_EQUAL(per_node[1].placement.Node(), 2u);
  BOOST_CHECK(per_node[1].channels == std::vector<size_t>({0, 2}));
  BOOST_CHECK_EQUAL(per_node[2].placement.Node(), 3u);
  BOOST_CHECK(per_node[2].channels == std::vector<size_t>({4}));
}

BOOST_AUTO_TEST_CASE(only_distributable_jobs_are_serialized) {
  aocommon::SerialOStream stream;
  BOOST_CHECK_THROW(SerializeJob(MockJob(1), stream), std::runtime_error);
  BOOST_CHECK_THROW(SerializeJobResult(MockJobResult(), stream), std::runtime_error);
}

BOOST_AUTO_TEST_CASE(unknown_job_types_are_rejected) {
  aocommon::SerialOStream ostream;
  ostream.UInt32(1000).UInt32(1);
  aocommon::SerialIStream istream(std::move(ostream));
  BOOST_CHECK_THROW(UnserializeJob(istream), std::runtime_error);
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace wsclean
