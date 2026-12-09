#include "mfsimagesjob.h"

#include <algorithm>
#include <atomic>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <aocommon/logger.h>
#include <aocommon/polarization.h>

#include <schaapcommon/threading/recursivefor.h>
#include <schaapcommon/threading/threadpool.h>

#include "../../io/imagefilename.h"
#include "../../math/imageoperations.h"
#include "../../structures/resources.h"
#include "../settings.h"

using aocommon::Logger;
using aocommon::Polarization;
using aocommon::PolarizationEnum;

namespace wsclean {

namespace {

// A task makes MFS images that belong together, e.g. a restored image with the MFS residual and
// model images that it is rendered from. It gets its own copy of the MFS info, and a limit in bytes
// on the memory of the channel images that MakeMFSImage() reads at once.
using MfsTask = std::function<void(OutputChannelInfo& info, size_t max_read_memory)>;

// MakeMFSImage() holds the MFS image (float) and weight (double) per pixel, as well as the channel
// images that it reads (float).
constexpr size_t kTaskBytesPerPixel = sizeof(float) + sizeof(double);
constexpr size_t kChannelImageBytesPerPixel = sizeof(float);

// The number of tasks that run at the same time. It is limited by the number of threads, the number
// of tasks and the available memory, where each task needs room for its own images and at least one
// channel image.
size_t NParallelTasks(const Settings& settings, size_t n_threads, size_t n_tasks) {
  const size_t bytes_per_task = (kTaskBytesPerPixel + kChannelImageBytesPerPixel) *
                                settings.trimmed_image_width * settings.trimmed_image_height;
  const size_t memory_limit = GetAvailableMemory(settings.mem_fraction, settings.abs_mem_limit) /
                              std::max<size_t>(1, bytes_per_task);
  return std::max<size_t>(1, std::min({n_threads, memory_limit, n_tasks}));
}

// The memory that is left after taking into account the tasks own images, divided over the tasks
// that run at the same time.
size_t MaxReadMemory(const Settings& settings, size_t n_parallel_tasks) {
  const size_t available_memory = GetAvailableMemory(settings.mem_fraction, settings.abs_mem_limit);
  const size_t tasks_memory = n_parallel_tasks * kTaskBytesPerPixel * settings.trimmed_image_width *
                              settings.trimmed_image_height;
  return available_memory > tasks_memory ? (available_memory - tasks_memory) / n_parallel_tasks : 0;
}

// Runs the tasks, as many at a time as NParallelTasks() allows, each with a copy of info and its
// MaxReadMemory(). There are two levels of parallelism. Several tasks make their MFS images at the
// same time, and inside a task MakeMFSImage() reads and adds the channel images in parallel loops.
// Both levels use the same threads, because the loops inside the tasks run as nested loops of the
// shared RecursiveFor.
void RunTasks(const Settings& settings, const std::vector<MfsTask>& tasks,
              const OutputChannelInfo& info) {
  const size_t n_parallel_tasks =
      NParallelTasks(settings, schaapcommon::ThreadPool::GetInstance().NThreads(), tasks.size());
  const size_t max_read_memory = MaxReadMemory(settings, n_parallel_tasks);
  const std::shared_ptr<schaapcommon::RecursiveFor> recursive_for =
      schaapcommon::RecursiveFor::GetSharedInstance();
  std::atomic<size_t> next_task = 0;
  recursive_for->Run(0, n_parallel_tasks, [&](size_t) {
    for (size_t task = next_task++; task < tasks.size(); task = next_task++) {
      OutputChannelInfo task_info = info;
      tasks[task](task_info, max_read_memory);
    }
  });
}

}  // namespace

std::unique_ptr<JobResult> MfsImagesJob::Run(JobContext& context) {
  const Settings& settings = context.settings;
  const std::vector<OutputChannelInfo>& channels = *info_per_channel_;
  const size_t interval = interval_index_;

  // One task per PSF direction, which fits the restoring beam into its copy of the MFS info.
  const bool psf_was_made =
      settings.deconvolution_iteration_count > 0 || settings.make_psf || settings.make_psf_only;
  const size_t n_psfs = psf_was_made ? std::max<size_t>(dd_psf_count_, 1) : 0;
  std::vector<OutputChannelInfo> psf_infos(n_psfs);
  std::vector<MfsTask> psf_tasks;
  // The PSF and beam images don't depend on the polarization, so they are made once, for the first.
  const PolarizationEnum first_pol = *settings.polarizations.begin();
  for (size_t direction = 0; direction != n_psfs; ++direction) {
    const std::optional<size_t> dd_psf_direction =
        dd_psf_count_ ? std::optional<size_t>(direction) : std::nullopt;
    psf_tasks.push_back([&settings, &channels, &psf_infos, interval, first_pol, direction,
                         dd_psf_direction](OutputChannelInfo& info, size_t max_read_memory) {
      math::MakeMFSImage(settings, channels, info, "psf", interval, first_pol,
                         ImageFilenameType::Psf, dd_psf_direction, max_read_memory);
      if (settings.save_psf_pb) {
        math::MakeMFSImage(settings, channels, info, "psf-pb", interval, first_pol,
                           ImageFilenameType::Psf, dd_psf_direction, max_read_memory);
      }
      psf_infos[direction] = std::move(info);
    });
  }

  // The tasks that make the other MFS images, which use the restoring beam of the central PSF.
  std::vector<MfsTask> image_tasks;
  const auto make_beam = [&settings, &channels, interval, first_pol](OutputChannelInfo& info,
                                                                     size_t max_read_memory,
                                                                     const std::string& suffix) {
    math::MakeMFSImage(settings, channels, info, suffix, interval, first_pol,
                       ImageFilenameType::Beam, std::nullopt, max_read_memory);
  };
  if (settings.GriddingUsesATerms()) {
    image_tasks.push_back([make_beam](OutputChannelInfo& info, size_t max_read_memory) {
      make_beam(info, max_read_memory, "");
    });
  } else if (settings.UsesBeam() &&
             (settings.facet_solution_files.empty() || settings.apply_facet_beam)) {
    // Facet solutions without a facet beam store no beam images. The other beams store the 16
    // elements of their (complex valued but Hermitian) Mueller matrices.
    constexpr size_t n_matrix_elements = 16;
    for (size_t element = 0; element != n_matrix_elements; ++element) {
      image_tasks.push_back([make_beam, element](OutputChannelInfo& info, size_t max_read_memory) {
        make_beam(info, max_read_memory, std::to_string(element));
      });
    }
  }

  for (const PolarizationEnum pol : settings.polarizations) {
    const auto make_image = [&settings, &channels, interval, pol](
                                OutputChannelInfo& info, size_t max_read_memory,
                                const std::string& suffix, ImageFilenameType type) {
      math::MakeMFSImage(settings, channels, info, suffix, interval, pol, type, std::nullopt,
                         max_read_memory);
    };

    // With both XY and YX, they are combined into the real and imaginary XY images, so YX has no
    // images of its own.
    const bool yx_is_in_xy =
        pol == Polarization::YX && settings.polarizations.count(Polarization::XY) != 0;
    if (yx_is_in_xy || settings.make_psf_only) {
      continue;
    }

    for (const bool is_imaginary : {false, true}) {
      if (is_imaginary && !Polarization::IsComplex(pol)) {
        continue;
      }
      const ImageFilenameType type =
          is_imaginary ? ImageFilenameType::Imaginary : ImageFilenameType::Normal;
      if (settings.is_dirty_saved) {
        image_tasks.push_back([make_image, type](OutputChannelInfo& info, size_t max_read_memory) {
          make_image(info, max_read_memory, "dirty", type);
        });
      }
      if (settings.deconvolution_iteration_count == 0) {
        image_tasks.push_back([make_image, type](OutputChannelInfo& info, size_t max_read_memory) {
          make_image(info, max_read_memory, "image", type);
        });
        if (settings.UsesBeam()) {
          image_tasks.push_back(
              [make_image, type](OutputChannelInfo& info, size_t max_read_memory) {
                make_image(info, max_read_memory, "image-pb", type);
              });
        }
      } else {
        // The restored image is rendered from the MFS residual and model images, so one task makes
        // all three.
        for (const bool is_pb_corrected : {false, true}) {
          if (is_pb_corrected && !settings.UsesBeam()) {
            continue;
          }
          const std::string pb_suffix = is_pb_corrected ? "-pb" : "";
          image_tasks.push_back([&settings, make_image, type, pb_suffix, interval, pol,
                                 is_imaginary,
                                 is_pb_corrected](OutputChannelInfo& info, size_t max_read_memory) {
            make_image(info, max_read_memory, "residual" + pb_suffix, type);
            make_image(info, max_read_memory, "model" + pb_suffix, type);
            math::RenderMFSImage(settings, info, interval, pol, is_imaginary, is_pb_corrected);
          });
        }
      }
    }
  }

  // The PSFs are made first, because the other MFS images use the restoring beam that they fit.
  if (!psf_tasks.empty()) {
    Logger::Debug << "Using PSF index " << info_for_mfs_.centralPsfIndex
                  << " for MF restoring beam fitting.\n";
    RunTasks(settings, psf_tasks, info_for_mfs_);
    const size_t central = dd_psf_count_ ? info_for_mfs_.centralPsfIndex : 0;
    // With an invalid central PSF index, the info stays unchanged.
    if (central < n_psfs) {
      info_for_mfs_ = std::move(psf_infos[central]);
    }
  }
  RunTasks(settings, image_tasks, info_for_mfs_);

  auto result = std::make_unique<Result>();
  result->info_for_mfs = std::move(info_for_mfs_);
  return result;
}

}  // namespace wsclean
