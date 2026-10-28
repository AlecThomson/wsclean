#ifndef SCHEDULING_JOB_SERIALIZATION_H_
#define SCHEDULING_JOB_SERIALIZATION_H_

#include <memory>

#include <aocommon/io/serialstreamfwd.h>

#include "job.h"

namespace wsclean {

/**
 * Writes a job, including its type and id, so that UnserializeJob() can
 * recreate it on another MPI node. Only the job types listed in
 * jobserialization.cpp can be serialized.
 */
void SerializeJob(const Job& job, aocommon::SerialOStream& stream);
std::unique_ptr<Job> UnserializeJob(aocommon::SerialIStream& stream);

// As SerializeJob(), for the result of a job.
void SerializeJobResult(const JobResult& result, aocommon::SerialOStream& stream);
std::unique_ptr<JobResult> UnserializeJobResult(aocommon::SerialIStream& stream);

}  // namespace wsclean

#endif
