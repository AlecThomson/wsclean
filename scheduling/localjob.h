#ifndef SCHEDULING_LOCAL_JOB_H_
#define SCHEDULING_LOCAL_JOB_H_

#include <aocommon/io/serialstreamfwd.h>

#include "job.h"

namespace wsclean {

/**
 * A job that always runs on the node that submits it: with MPI, that is the
 * main node. Local jobs may therefore refer to data of the main node, such as
 * image caches, instead of holding self-contained copies of their input.
 * Such data is passed by reference to the constructor and kept as a pointer
 * member, so that jobs remain assignable (C++ Core Guidelines C.12).
 *
 * Making a local job distributable means deriving it from DistributableJob
 * instead, making it self-contained and adding it to the job types in jobserialization.cpp.
 */
class LocalJob : public Job {
 protected:
  LocalJob() = default;
};

/**
 * The result of a LocalJob. It never leaves its node, so it is not serialized.
 */
class LocalJobResult : public JobResult {
 public:
  void Serialize(aocommon::SerialOStream& stream) const override {}
  void Unserialize(aocommon::SerialIStream& stream) override {}
};

/**
 * The result of a LocalJob that only has side effects, e.g. writing images.
 */
class EmptyJobResult final : public LocalJobResult {};

}  // namespace wsclean

#endif
