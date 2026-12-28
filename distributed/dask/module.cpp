// Python module that runs WSClean with a job transport and workers that are implemented in Python,
// see __init__.py.

#include <cstddef>
#include <cstdint>
#include <functional>
#include <future>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <aocommon/checkblas.h>
#include <aocommon/io/serialistream.h>
#include <aocommon/io/serialostream.h>
#include <aocommon/uvector.h>

#include "../../main/commandline.h"
#include "../../main/settings.h"
#include "../../main/wsclean.h"
#include "../../scheduling/jobserialization.h"
#include "../../scheduling/jobtransport.h"
#include "../../scheduling/threadedscheduler.h"

#include "../nodesettings.h"

namespace py = pybind11;

namespace wsclean {
namespace {

aocommon::UVector<unsigned char> ToVector(const py::bytes& bytes) {
  const std::string_view view(bytes);
  return aocommon::UVector<unsigned char>(view.begin(), view.end());
}

// Calls a Python function from a thread that doesn't hold the GIL. Python exceptions are converted
// here, because their C++ counterpart may only be destroyed while holding the GIL.
void CallPython(const std::function<void()>& function) {
  std::string error;
  {
    py::gil_scoped_acquire gil;
    try {
      function();
    } catch (py::error_already_set& e) {
      error = e.what();
    }
  }
  if (!error.empty()) throw std::runtime_error(error);
}

class PythonTransport final : public JobTransport {
 public:
  PythonTransport(py::function start, py::function submit)
      : start_(std::move(start)), submit_(std::move(submit)) {}

  void Start(size_t n_writer_groups, size_t n_parallel_jobs) override {
    CallPython([&]() { start_(n_writer_groups, n_parallel_jobs); });
  }

  void Submit(size_t node, uint32_t job_id, const std::string& description,
              const unsigned char* data, size_t size) override {
    CallPython([&]() {
      submit_(node, job_id, description, py::bytes(reinterpret_cast<const char*>(data), size));
    });
  }

 private:
  py::function start_;
  py::function submit_;
};

// Parses the command line, like all processes of wsclean-mp do. The driver only does the work of
// the main node, so gridding is done by the workers.
void ParseCommandLine(WSClean& wsclean, const std::vector<std::string>& arguments, size_t n_workers,
                      bool is_worker) {
  std::vector<const char*> argv{"wsclean"};
  for (const std::string& argument : arguments) argv.push_back(argument.c_str());
  constexpr bool kInMemory = false;
  if (!CommandLine::ParseWithoutValidation(wsclean, argv.size(), argv.data(), is_worker,
                                           kInMemory)) {
    throw std::invalid_argument("The WSClean command line does not specify a run");
  }
  Settings& settings = wsclean.GetSettings();
  settings.master_does_work = false;
  SetNodeSettings(settings, n_workers + 1);
  CommandLine::Validate(wsclean);
}

class Driver {
 public:
  Driver(const std::vector<std::string>& arguments, size_t n_workers, py::function start,
         py::function submit)
      : transport_(std::move(start), std::move(submit)) {
    check_openblas_multithreading();
    ParseCommandLine(wsclean_, arguments, n_workers, false);
    wsclean_.GetSettings().job_transport = &transport_;
  }

  void Run() { CommandLine::Run(wsclean_); }

  void Deliver(uint32_t job_id, const py::bytes& result) {
    aocommon::UVector<unsigned char> data = ToVector(result);
    py::gil_scoped_release release;
    transport_.Deliver(job_id, std::move(data));
  }

  void Fail(uint32_t job_id, const std::string& error) { transport_.Fail(job_id, error); }

 private:
  PythonTransport transport_;
  WSClean wsclean_;
};

class Worker {
 public:
  Worker(const std::vector<std::string>& arguments, size_t n_workers) {
    ParseCommandLine(wsclean_, arguments, n_workers, true);
    const Settings& settings = wsclean_.GetSettings();
    CommandLine::InitializeLibraries(settings);
    if (settings.mode == Settings::PredictMode) wsclean_.InitializePredictImageSettings();
    constexpr bool kForwardResults = true;
    scheduler_ =
        std::make_unique<ThreadedScheduler>(settings.parallel_gridding, settings, kForwardResults);
  }

  void Start(size_t n_writer_groups, size_t n_parallel_jobs) {
    scheduler_->Start(n_writer_groups, n_parallel_jobs);
  }

  // Runs a job and waits for its result. Can be called from several threads.
  py::bytes Run(const py::bytes& job_data) {
    aocommon::UVector<unsigned char> data = ToVector(job_data);
    aocommon::SerialOStream result_stream;
    {
      py::gil_scoped_release release;
      aocommon::SerialIStream job_stream(std::move(data));
      auto promise = std::make_shared<std::promise<std::unique_ptr<JobResult>>>();
      std::future<std::unique_ptr<JobResult>> future = promise->get_future();
      scheduler_->Run(UnserializeJob(job_stream), [promise](std::unique_ptr<JobResult> result) {
        promise->set_value(std::move(result));
      });
      SerializeJobResult(*future.get(), result_stream);
    }
    return py::bytes(reinterpret_cast<const char*>(result_stream.data()), result_stream.size());
  }

 private:
  WSClean wsclean_;
  std::unique_ptr<ThreadedScheduler> scheduler_;
};

}  // namespace
}  // namespace wsclean

PYBIND11_MODULE(_core, m) {
  using Release = py::call_guard<py::gil_scoped_release>;
  py::class_<wsclean::Driver>(m, "Driver")
      .def(py::init<const std::vector<std::string>&, size_t, py::function, py::function>())
      .def("run", &wsclean::Driver::Run, Release())
      .def("deliver", &wsclean::Driver::Deliver)
      .def("fail", &wsclean::Driver::Fail, Release());
  py::class_<wsclean::Worker>(m, "Worker")
      .def(py::init<const std::vector<std::string>&, size_t>(), Release())
      .def("start", &wsclean::Worker::Start, Release())
      .def("run", &wsclean::Worker::Run);
}
