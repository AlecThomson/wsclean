#include "worker.h"

#include "jobmessage.h"

#include "../main/commandline.h"
#include "../main/wsclean.h"

#include <aocommon/checkblas.h>
#include <aocommon/logger.h>

#include <chrono>
#include <exception>
#include <iostream>
#include <thread>

#include <mpi.h>

using aocommon::Logger;

using wsclean::CommandLine;
using wsclean::JobMessage;
using wsclean::Settings;
using wsclean::Worker;
using wsclean::WSClean;

namespace {
// Gives the main node an opportunity to log errors before any worker aborts all processes.
constexpr std::chrono::minutes kStartupAbortDelay(2);

void SetMpiSettings(Settings& settings, size_t n_nodes) {
  settings.n_mpi_nodes = n_nodes;

  if (settings.channel_to_node.empty()) {
    // Create a default channel-to-node mapping.
    settings.channel_to_node.reserve(settings.channels_out);
    if (!settings.master_does_work) --n_nodes;
    for (size_t channelIndex = 0; channelIndex < settings.channels_out; ++channelIndex) {
      // Use a round-robin distribution, since later channels have higher
      // frequencies and gridding is therefore more expensive.
      size_t node_index = channelIndex % n_nodes;
      if (!settings.master_does_work) ++node_index;
      settings.channel_to_node.push_back(node_index);
    }
  }
}
}  // namespace

int main(int argc, char* argv[]) {
  int provided;
  MPI_Init_thread(&argc, &argv, MPI_THREAD_MULTIPLE, &provided);
  if (provided != MPI_THREAD_MULTIPLE) {
    std::cout << "This MPI implementation does not support multiple threads.\n";
    MPI_Abort(MPI_COMM_WORLD, 1);
  }

  int result = 0;
  WSClean wsclean;
  int world_size, rank;
  MPI_Comm_size(MPI_COMM_WORLD, &world_size);
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  bool main = (rank == 0);

  char hostname[256];
  gethostname(hostname, sizeof(hostname));
  std::cout << "Node " << rank << ", PID " << getpid() << " on " << hostname << "\n";

  // During parsing of parameters, we don't want all processes to report
  // bad parameters. This variable is used to keep track if full errors
  // should be reported
  bool shortException = false;
  // True once this process has finished its startup; see MPI_Abort() below.
  bool is_running = false;
  try {
    bool parseResult = false;
    shortException = !main;
    constexpr bool kInMemory = false;
    parseResult = CommandLine::ParseWithoutValidation(wsclean, argc, const_cast<const char**>(argv),
                                                      !main, kInMemory);
    shortException = !main && !Logger::IsVerbose();
    check_openblas_multithreading();
    if (parseResult) {
      Settings& settings = wsclean.GetSettings();
      SetMpiSettings(settings, world_size);
      CommandLine::Validate(wsclean);
      shortException = false;
      is_running = true;
      if (main) {
        CommandLine::Run(wsclean);
        const JobMessage message(JobMessage::Type::kFinish, 0);
        aocommon::SerialOStream msgStream;
        message.Serialize(msgStream);
        for (int i = 1; i != world_size; ++i) {
          MPI_Send(msgStream.data(), msgStream.size(), MPI_BYTE, i, 0, MPI_COMM_WORLD);
        }
      } else {
        CommandLine::InitializeLibraries(settings);
        if (settings.mode == Settings::PredictMode) {
          wsclean.InitializePredictImageSettings();
        }
        Worker worker(settings);
        worker.Run();
      }
    }
    Logger::Error << "Process " << rank << " finished.\n";
  } catch (std::exception& e) {
    if (shortException)
      Logger::Error << "Process " << rank << " stopped because of an exception.\n";
    else {
      Logger::Error << "+ + + + + + + + + + + + + + + + + + +\n"
                    << "+ An exception occured in process " << rank << ":\n";
      std::istringstream iss(e.what());
      for (std::string line; std::getline(iss, line);) {
        Logger::Error << "+ >>> " << line << "\n";
      }
      Logger::Error << "+ + + + + + + + + + + + + + + + + + +\n";
    }
    result = -1;
    // A failing process aborts all processes, because otherwise the other processes would stall
    // waiting for the failed node forever. During startup, a worker should first wait, see
    // kStartupAbortDelay.
    if (!main && !is_running) std::this_thread::sleep_for(kStartupAbortDelay);
    MPI_Abort(MPI_COMM_WORLD, result);
  }
  MPI_Finalize();
  return result;
}
