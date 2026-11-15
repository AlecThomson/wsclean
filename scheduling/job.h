#ifndef SCHEDULING_JOB_H_
#define SCHEDULING_JOB_H_

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include <aocommon/io/serialstreamfwd.h>

#include "../main/settings.h"
#include "../structures/resources.h"

#include "jobdistribution.h"

namespace wsclean {

class JobScheduler;

/**
 * When a job, or a part of it, ran, for the job statistics, see JobMetrics. Times are in
 * microseconds since the Unix epoch, so that the times of different MPI nodes can be compared.
 */
struct JobRunTiming {
  int64_t start = 0;
  int64_t end = 0;

  void Serialize(aocommon::SerialOStream& stream) const;
  void Unserialize(aocommon::SerialIStream& stream);
};

// The current time for JobRunTiming, in microseconds since the Unix epoch.
int64_t JobClockNow();

/**
 * The result of a Job. Each job type has its own result type.
 */
class JobResult {
 public:
  virtual ~JobResult() = default;

  // Serializes the fields of the derived result. The id is serialized by
  // SerializeJobResult().
  virtual void Serialize(aocommon::SerialOStream& stream) const = 0;
  virtual void Unserialize(aocommon::SerialIStream& stream) = 0;

  // The unique_id of the Job that produced the result.
  uint32_t unique_id = 0;

  // Empty, unless the job failed: then it describes the error. Errors of jobs
  // that run in MPI mode are passed to the main node this way, which then
  // throws.
  std::string error;

  // When the parts of the job ran. Filled in by the scheduler that ran the job, and serialized by
  // SerializeJobResult().
  std::vector<JobRunTiming> run_timings;

 protected:
  JobResult() = default;
  JobResult(const JobResult&) = delete;
  JobResult(JobResult&&) noexcept = default;
  JobResult& operator=(const JobResult&) = delete;
  JobResult& operator=(JobResult&&) noexcept = default;
};

/**
 * The result of a job that failed before it produced a result of its own type.
 * It only holds the error.
 */
class FailedJobResult final : public JobResult {
 public:
  FailedJobResult() = default;
  void Serialize(aocommon::SerialOStream& stream) const override {}
  void Unserialize(aocommon::SerialIStream& stream) override {}
};

// What a job can use while it runs.
struct JobContext {
  const Settings& settings;
  // The resources assigned to the job.
  Resources resources;
  // The scheduler that runs the job.
  JobScheduler& scheduler;
};

/**
 * A large unit of work, which a JobScheduler runs on a node.
 *
 * Jobs and tasks:
 * - The imaging in wsclean.cpp submits jobs to a JobScheduler. A job is the
 *   unit that the schedulers handle: they decide on which node it runs, and
 *   when. With MPI, a job may be sent to another node; see DistributableJob.
 * - On its node, the code that executes a job may divide the work further,
 *   into tasks: for example, MSGridderManager divides the gridding of a job
 *   over parallel gridders and threads. Tasks never leave the node, and the
 *   schedulers do not know about them.
 * - Each job uses one slot of a node: the resources of the node divided by the
 *   number of jobs that run in parallel (see JobScheduler::Start()). The number
 *   of parallel jobs is chosen to suit the jobs, e.g. fewer for gridding jobs
 *   that run several gridders.
 * - A batched gridding job that is finishing may steal the next job from the
 *   queue of the threaded scheduler. The two jobs then share the worker pool
 *   of the finishing job, which keeps its threads busy while its last
 *   gridders finish. A node may then temporarily run more jobs than it has
 *   slots, without using more threads.
 * - Without shared reads and writes, the threaded scheduler runs the facets of
 *   a gridding job as separate parts of the job, each in its own slot. These
 *   parts are an exception to the above, which may disappear when gridding
 *   without shared reads and writes is no longer needed.
 *
 * To make a job type distributable over MPI nodes, derive it from
 * DistributableJob and add it to the job types in jobserialization.cpp.
 */
class Job {
 public:
  virtual ~Job() = default;

  // Runs the job and returns its result.
  virtual std::unique_ptr<JobResult> Run(JobContext& context) = 0;

  // Short name of the kind of job, e.g. "invert" or "deconvolution", for log messages and the job
  // timings, see JobMetrics.
  virtual std::string Description() const { return "unnamed"; }

  // Serializes the fields of the derived job, for sending it to a worker
  // node. The id is serialized by SerializeJob().
  virtual void Serialize(aocommon::SerialOStream& stream) const {}
  virtual void Unserialize(aocommon::SerialIStream& stream) {}

  static constexpr uint32_t kUnassignedId = 0;

  // Identifies the job and its result. It is assigned by the JobScheduler
  // that the job is submitted to.
  uint32_t unique_id = kUnassignedId;

 protected:
  Job() = default;
  Job(const Job&) = delete;
  Job(Job&&) noexcept = default;
  Job& operator=(const Job&) = delete;
  Job& operator=(Job&&) noexcept = default;
};

/**
 * A job that may be sent to another MPI node. Such a job must be
 * self-contained, because it can not refer to data of the main node, and its
 * type must be added to the job types in jobserialization.cpp.
 * Its type doesn't choose where it runs: whoever makes the job gives it a
 * JobDistribution.
 */
class DistributableJob : public Job {
 public:
  // How the job is distributed over the MPI nodes, chosen by whoever makes the
  // job. Only the main node uses it, so it is not serialized, and it is empty
  // in a job that was received by a worker node.
  const std::optional<JobDistribution>& Distribution() const { return distribution_; }

 protected:
  explicit DistributableJob(JobDistribution distribution) : distribution_(distribution) {}
  // For receiving a job on a worker node.
  DistributableJob() = default;

 private:
  std::optional<JobDistribution> distribution_;
};

}  // namespace wsclean

#endif
