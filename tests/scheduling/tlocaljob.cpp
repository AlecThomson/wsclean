#include "../../scheduling/localjob.h"

#include <memory>
#include <stdexcept>
#include <thread>

#include <aocommon/io/serialostream.h>

#include <boost/test/unit_test.hpp>

#include "../../main/settings.h"
#include "../../scheduling/jobserialization.h"
#include "../../scheduling/threadedscheduler.h"

namespace wsclean {

namespace {

struct LocalMockResult final : public LocalJobResult {
  size_t n_cpus = 0;
  std::thread::id thread;
};

class LocalMockJob final : public LocalJob {
 public:
  using Result = LocalMockResult;

  std::unique_ptr<JobResult> Run(JobContext& context) override {
    auto result = std::make_unique<LocalMockResult>();
    result->n_cpus = context.resources.NCpus();
    result->thread = std::this_thread::get_id();
    return result;
  }
};

}  // namespace

BOOST_AUTO_TEST_SUITE(local_job)

BOOST_AUTO_TEST_CASE(result_is_not_serializable) {
  // Local results never leave their node, so they can not be serialized.
  aocommon::SerialOStream stream;
  BOOST_CHECK_THROW(SerializeJobResult(EmptyJobResult(), stream), std::runtime_error);
}

BOOST_AUTO_TEST_CASE(one_parallel_job_gets_all_threads) {
  // This is how top-level jobs run: one at a time, each with all
  // threads of the node.
  Settings settings;
  settings.thread_count = 4;
  ThreadedScheduler scheduler(0, settings);
  scheduler.Start(0, 4);
  scheduler.Start(0, 1);

  size_t n_cpus = 0;
  std::thread::id job_thread;
  scheduler.Run(LocalMockJob(), [&](LocalMockResult& result) {
    n_cpus = result.n_cpus;
    job_thread = result.thread;
  });
  scheduler.Finish();
  BOOST_CHECK_EQUAL(n_cpus, 4u);
  // The job runs in a thread of the scheduler, not in the calling thread.
  BOOST_CHECK(job_thread != std::thread::id());
  BOOST_CHECK(job_thread != std::this_thread::get_id());
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace wsclean
