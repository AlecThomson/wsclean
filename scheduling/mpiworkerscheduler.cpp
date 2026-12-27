#include "mpiworkerscheduler.h"

#include <string>

#include <mpi.h>

#include <aocommon/io/serialostream.h>
#include <aocommon/io/serialistream.h>
#include <aocommon/logger.h>

#include "jobserialization.h"

#include "../distributed/jobmessage.h"
#include "../distributed/mpibig.h"

namespace wsclean {

namespace {
constexpr int kMainNode = 0;
constexpr int kTag = 0;
// The local scheduler passes results and errors on to this scheduler, see ThreadedScheduler().
constexpr bool kForwardResults = true;
}  // namespace

MpiWorkerScheduler::MpiWorkerScheduler(const Settings& settings)
    : JobScheduler{settings},
      rank_{-1},
      local_scheduler_{settings.parallel_gridding, settings, kForwardResults} {
  MPI_Comm_rank(MPI_COMM_WORLD, &rank_);
  local_scheduler_.SetWriterLockManager(*this);
}

void MpiWorkerScheduler::RunJob(std::unique_ptr<Job> job, JobCallback ignored_callback) {
  const uint32_t job_id = job->unique_id;
  const std::string description = job->Description() + " job";
  aocommon::Logger::Info << "Worker node " + std::to_string(rank_) + " is starting " + description +
                                " " + std::to_string(job_id) + ".\n";
  local_scheduler_.Run(std::move(job), [this, job_id,
                                        description](std::unique_ptr<JobResult> result) {
    aocommon::Logger::Info << "Worker node " + std::to_string(rank_) + " has finished " +
                                  description + " " + std::to_string(job_id) + ".\n";
    // In MPI mode, the scheduler always provides a result, which holds the
    // error if the job failed.
    assert(result);
    if (!result->error.empty()) {
      aocommon::Logger::Error << "Worker node " + std::to_string(rank_) + ": " + description + " " +
                                     std::to_string(job_id) + " failed:\n" + result->error + "\n";
    }

    aocommon::SerialOStream resStream;
    resStream.UInt64(0);  // reserve nr of packages for MPI_Send_Big
    SerializeJobResult(*result, resStream);

    const JobMessage message(JobMessage::Type::kJobResult, resStream.size());
    aocommon::SerialOStream msgStream;
    message.Serialize(msgStream);
    assert(msgStream.size() == JobMessage::kSerializedSize);

    std::lock_guard<std::mutex> lock(mutex_);
    MPI_Send(msgStream.data(), msgStream.size(), MPI_BYTE, kMainNode, kTag, MPI_COMM_WORLD);
    MPI_Send_Big(resStream.data(), resStream.size(), kMainNode, kTag, MPI_COMM_WORLD,
                 GetSettings().max_mpi_message_size);
  });
}

}  // namespace wsclean
