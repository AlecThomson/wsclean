#include "worker.h"

#include <mpi.h>

#include <aocommon/io/serialistream.h>
#include <aocommon/io/serialostream.h>
#include <aocommon/logger.h>

#include "../scheduling/griddingjob.h"

#include "jobmessage.h"
#include "mpibig.h"

namespace wsclean {

namespace {
constexpr int kMainNode = 0;
constexpr int kTag = 0;
}  // namespace

void Worker::Run() {
  JobMessage message;
  const size_t maximum_message_size = scheduler_.GetSettings().maxMpiMessageSize;

  do {
    MPI_Status status;

    aocommon::UVector<unsigned char> buffer(JobMessage::kSerializedSize);
    MPI_Recv(buffer.data(), JobMessage::kSerializedSize, MPI_BYTE, kMainNode, kTag, MPI_COMM_WORLD,
             &status);
    aocommon::SerialIStream stream(std::move(buffer));
    message.Unserialize(stream);

    switch (message.type) {
      case JobMessage::Type::kStart:
        scheduler_.Start(message.n_writer_groups, message.n_parallel_jobs);
        break;

      case JobMessage::Type::kFinish:
        // The do..while loop will exit, too.
        break;

      case JobMessage::Type::kGriddingRequest: {
        buffer.resize(message.body_size);
        MPI_Recv_Big(buffer.data(), message.body_size, kMainNode, kTag, MPI_COMM_WORLD, &status,
                     maximum_message_size);
        aocommon::SerialIStream stream(std::move(buffer));
        stream.UInt64();  // skip the nr of packages

        GriddingJob job;
        job.Unserialize(stream);
        scheduler_.Run(std::move(job), [](GriddingJobResult&) {});
        break;
      }

      default:
        aocommon::Logger::Warn << "wsclean-mp MPI worker received an unknown message type!\n";
        break;
    }

  } while (message.type != JobMessage::Type::kFinish);
  aocommon::Logger::Info << "Worker node " << scheduler_.Rank() << " received exit message.\n";
}

}  // namespace wsclean
