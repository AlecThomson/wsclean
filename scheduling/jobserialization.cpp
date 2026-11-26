#include "jobserialization.h"

#include <cstdint>
#include <stdexcept>
#include <string>

#include <aocommon/io/serialistream.h>
#include <aocommon/io/serialostream.h>

#include "../main/jobs/channelresetmodelcolumnsjob.h"
#include "../main/jobs/reorderpiecejob.h"
#include "../main/jobs/primarybeamjob.h"
#include "../main/jobs/weightgriddingjob.h"
#include "griddingjob.h"
#include "griddingjobresult.h"

namespace wsclean {

namespace {
// The types of the jobs and results that can be sent between MPI nodes. A worker that
// receives a job or result must create an object of its type; the messages identify the
// type with these values.
enum class JobType : uint32_t {
  kGridding,
  kChannelResetModelColumns,
  kWeightGridding,
  kReorderPiece,
  kPrimaryBeam,
  // The result of a job that failed before it produced a result of its own type.
  kFailed,
};

JobType GetJobType(const Job& job) {
  if (dynamic_cast<const GriddingJob*>(&job)) return JobType::kGridding;
  if (dynamic_cast<const ChannelResetModelColumnsJob*>(&job))
    return JobType::kChannelResetModelColumns;
  if (dynamic_cast<const WeightGriddingJob*>(&job)) return JobType::kWeightGridding;
  if (dynamic_cast<const ReorderPieceJob*>(&job)) return JobType::kReorderPiece;
  if (dynamic_cast<const PrimaryBeamJob*>(&job)) return JobType::kPrimaryBeam;
  throw std::runtime_error("This type of job can not be sent to another node");
}

JobType GetResultType(const JobResult& result) {
  if (dynamic_cast<const GriddingJobResult*>(&result)) return JobType::kGridding;
  if (dynamic_cast<const ChannelResetModelColumnsJobResult*>(&result))
    return JobType::kChannelResetModelColumns;
  if (dynamic_cast<const WeightGriddingJobResult*>(&result)) return JobType::kWeightGridding;
  if (dynamic_cast<const ReorderPieceJobResult*>(&result)) return JobType::kReorderPiece;
  if (dynamic_cast<const PrimaryBeamJobResult*>(&result)) return JobType::kPrimaryBeam;
  if (dynamic_cast<const FailedJobResult*>(&result)) return JobType::kFailed;
  throw std::runtime_error("This type of job result can not be sent to another node");
}

std::unique_ptr<Job> MakeJob(uint32_t type) {
  switch (static_cast<JobType>(type)) {
    case JobType::kGridding:
      return std::make_unique<GriddingJob>();
    case JobType::kChannelResetModelColumns:
      return std::make_unique<ChannelResetModelColumnsJob>();
    case JobType::kWeightGridding:
      return std::make_unique<WeightGriddingJob>();
    case JobType::kReorderPiece:
      return std::make_unique<ReorderPieceJob>();
    case JobType::kPrimaryBeam:
      return std::make_unique<PrimaryBeamJob>();
    case JobType::kFailed:
      // A failed result has no job.
      break;
  }
  throw std::runtime_error("Received a job of unknown type " + std::to_string(type));
}

std::unique_ptr<JobResult> MakeResult(uint32_t type) {
  switch (static_cast<JobType>(type)) {
    case JobType::kGridding:
      return std::make_unique<GriddingJobResult>();
    case JobType::kChannelResetModelColumns:
      return std::make_unique<ChannelResetModelColumnsJobResult>();
    case JobType::kWeightGridding:
      return std::make_unique<WeightGriddingJobResult>();
    case JobType::kReorderPiece:
      return std::make_unique<ReorderPieceJobResult>();
    case JobType::kPrimaryBeam:
      return std::make_unique<PrimaryBeamJobResult>();
    case JobType::kFailed:
      return std::make_unique<FailedJobResult>();
  }
  throw std::runtime_error("Received a job result of unknown type " + std::to_string(type));
}
}  // namespace

void JobRunTiming::Serialize(aocommon::SerialOStream& stream) const {
  stream.UInt64(start).UInt64(end);
}

void JobRunTiming::Unserialize(aocommon::SerialIStream& stream) {
  stream.UInt64(start).UInt64(end);
}

void SerializeJob(const Job& job, aocommon::SerialOStream& stream) {
  stream.UInt32(static_cast<uint32_t>(GetJobType(job))).UInt32(job.unique_id);
  job.Serialize(stream);
}

std::unique_ptr<Job> UnserializeJob(aocommon::SerialIStream& stream) {
  std::unique_ptr<Job> job = MakeJob(stream.UInt32());
  stream.UInt32(job->unique_id);
  job->Unserialize(stream);
  return job;
}

void SerializeJobResult(const JobResult& result, aocommon::SerialOStream& stream) {
  stream.UInt32(static_cast<uint32_t>(GetResultType(result)))
      .UInt32(result.unique_id)
      .String(result.error)
      .ObjectVector(result.run_timings);
  result.Serialize(stream);
}

std::unique_ptr<JobResult> UnserializeJobResult(aocommon::SerialIStream& stream) {
  std::unique_ptr<JobResult> result = MakeResult(stream.UInt32());
  stream.UInt32(result->unique_id).String(result->error).ObjectVector(result->run_timings);
  result->Unserialize(stream);
  return result;
}

}  // namespace wsclean
