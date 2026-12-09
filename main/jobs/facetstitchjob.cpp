#include "facetstitchjob.h"

#include "../../io/cachedimageset.h"
#include "../../io/psfprocessing.h"
#include "../../math/imageoperations.h"
#include "../../math/tophatconvolution.h"
#include "../../structures/resources.h"
#include "../settings.h"

#include <aocommon/logger.h>

#include <schaapcommon/facets/facetimage.h>
#include <schaapcommon/threading/recursivefor.h>
#include <schaapcommon/threading/staticfor.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <vector>

using aocommon::Image;
using aocommon::Logger;
using aocommon::Polarization;
using aocommon::PolarizationEnum;

namespace wsclean {

namespace {

constexpr int64_t kBytesPerGiB = 1024ll * 1024ll * 1024ll;

struct StitchSqGroupJob {
  size_t squared_group_index = 0;
  ImagingTable squared_group;
  StitchImageType type = StitchImageType::kOther;
  bool apply_correction = false;
  bool apply_matrix = false;
  size_t estimated_job_bytes = 0;
  size_t required_memory_slots = 1;
};

struct StitchSqGroupWorkspace {
  StitchSqGroupWorkspace(size_t image_width, size_t image_height)
      : full_image(image_width, image_height), facet_image(image_width, image_height, 1) {}

  Image full_image;
  std::unique_ptr<Image> weight_image;
  schaapcommon::facets::FacetImage facet_image;
};

struct StitchExecutionPlan {
  std::vector<StitchSqGroupJob> jobs;
  size_t cpu_parallelism = 1;
  size_t image_slot_bytes = sizeof(float);
  size_t total_memory_slots = 1;
};

// What the stitching of all squared groups shares.
struct StitchContext {
  const Settings& settings;
  std::vector<OutputChannelInfo>& info_per_channel;
  const WSCFitsWriterFactory& writer_factory;
  // Protects central_psf_index.
  std::mutex mutex{};
  std::optional<size_t> central_psf_index{};
};

std::map<PolarizationEnum, Image> LoadAndApplyFacetCorrection(
    const ImagingTable& polarized_facet_entries, CachedImageSet& image_cache,
    const Settings& settings, const std::vector<OutputChannelInfo>& info_per_channel) {
  std::map<PolarizationEnum, Image> corrected_images;
  std::vector<Image> facet_images;
  facet_images.reserve(polarized_facet_entries.EntryCount());

  for (const ImagingTableEntry& facet_entry : polarized_facet_entries) {
    const schaapcommon::facets::BoundingBox& box = facet_entry.facet->GetTrimmedBoundingBox();
    Image& facet_image = facet_images.emplace_back(box.Width(), box.Height());
    image_cache.LoadFacet(facet_image.Data(), facet_entry.polarization,
                          facet_entry.outputChannelIndex, facet_entry.facetIndex,
                          facet_entry.facet.get(), false);
  }

  const size_t channel_index = polarized_facet_entries.begin()->outputChannelIndex;
  const size_t facet_index = polarized_facet_entries.begin()->facetIndex;
  const double stokes_i_sqrt = std::sqrt(
      info_per_channel[channel_index].averageFacetCorrection[facet_index].GetStokesIValue());
  aocommon::HMC4x4 matrix =
      info_per_channel[channel_index].averageFacetCorrection[facet_index].GetMatrixValue();
  if (matrix.Invert()) {
    if (Polarization::HasFullStokesPolarization(settings.polarizations)) {
      std::array<Image*, 4> images{&facet_images[0], &facet_images[1], &facet_images[2],
                                   &facet_images[3]};
      math::CorrectImagesForMuellerMatrix(matrix * stokes_i_sqrt, images);
    } else if (settings.polarizations == std::set{PolarizationEnum::XX, PolarizationEnum::YY}) {
      std::array<Image*, 2> images{&facet_images[0], &facet_images[1]};
      math::CorrectDualImagesForMuellerMatrix(matrix * stokes_i_sqrt, images);
    } else {
      Logger::Warn << "Warning: Performing facet corrections with incomplete "
                      "Stokes images. This may not\n"
                      "correct for polarization leakage well.\n";

      for (PolarizationEnum p : settings.polarizations) {
        if (!Polarization::IsStokes(p)) {
          throw std::runtime_error(
              "A polarized facet correction was requested that is not "
              "implemented: facet corrections can only be applied on Stokes "
              "images or on the combination of XX and YY.");
        }
      }

      std::array<Image*, 4> images{nullptr, nullptr, nullptr, nullptr};
      auto facet_image_iterator = facet_images.begin();
      for (PolarizationEnum p : settings.polarizations) {
        const size_t pol_index = Polarization::StokesToIndex(p);
        images[pol_index] = &*facet_image_iterator;
        ++facet_image_iterator;
      }

      Image zero_images[4];
      for (size_t i = 0; i != images.size(); ++i) {
        if (!images[i]) {
          zero_images[i] = Image(facet_images.front().Width(), facet_images.front().Height(), 0.0f);
          images[i] = &zero_images[i];
        }
      }
      math::CorrectImagesForMuellerMatrix(matrix * stokes_i_sqrt, images);
    }
  } else {
    Logger::Warn << "Warning: Facet correction matrix is singular: can't be "
                    "inverted.\n";
    for (Image& image : facet_images) {
      image = std::numeric_limits<float>::quiet_NaN();
    }
  }

  for (size_t polarization_index = 0; polarization_index != facet_images.size();
       ++polarization_index) {
    corrected_images.emplace(polarized_facet_entries[polarization_index].polarization,
                             std::move(facet_images[polarization_index]));
  }
  return corrected_images;
}

void StitchSingleGroup(const ImagingTable::Group& facet_group, size_t image_index,
                       CachedImageSet& image_cache, StitchImageType type, Image& full_image,
                       std::unique_ptr<Image>& weight_image,
                       schaapcommon::facets::FacetImage& facet_image, bool apply_scalar,
                       const std::map<size_t, ImagingTable>& facets_by_index,
                       StitchContext& context) {
  const Settings& settings = context.settings;
  const std::vector<OutputChannelInfo>& info_per_channel = context.info_per_channel;
  const size_t feather_size =
      (type == StitchImageType::kFacetPbModel) ? 0 : settings.GetFeatherSize();
  const bool is_imaginary = (image_index == 1);
  const bool apply_matrix = !facets_by_index.empty() && !is_imaginary;
  full_image = 0.0f;
  if (feather_size != 0) {
    if (weight_image)
      *weight_image = 0.0f;
    else
      weight_image = std::make_unique<Image>(settings.trimmed_image_width,
                                             settings.trimmed_image_height, 0.0f);
  }
  for (const std::shared_ptr<ImagingTableEntry>& facet_entry : facet_group) {
    facet_image.SetFacet(*facet_entry->facet, true);
    if (apply_matrix) {
      const auto facet_iter = facets_by_index.find(facet_entry->facetIndex);
      if (facet_iter == facets_by_index.end()) {
        throw std::runtime_error("Missing facet correction input for stitch task");
      }
      std::map<PolarizationEnum, Image> corrected_images =
          LoadAndApplyFacetCorrection(facet_iter->second, image_cache, settings, info_per_channel);
      const auto image_iter = corrected_images.find(facet_entry->polarization);
      if (image_iter == corrected_images.end()) {
        throw std::runtime_error("Missing corrected polarization image for stitch task");
      }
      std::copy(image_iter->second.begin(), image_iter->second.end(), facet_image.Data(0));
    } else {
      image_cache.LoadFacet(facet_image.Data(0), facet_entry->polarization,
                            facet_entry->outputChannelIndex, facet_entry->facetIndex,
                            facet_entry->facet.get(), is_imaginary);
    }

    if (apply_scalar) {
      const size_t channel_index = facet_entry->outputChannelIndex;
      const double factor = info_per_channel[channel_index]
                                .averageFacetCorrection[facet_entry->facetIndex]
                                .GetStokesIValue();
      facet_image *= 1.0 / std::sqrt(factor);
    }

    if (feather_size != 0) {
      const aocommon::Image mask =
          CreateFeatheredFacetMask(facet_image, *facet_entry->facet, feather_size);
      facet_image.AddWithMask(full_image.Data(), weight_image->Data(), mask, 0);
    } else {
      facet_image.AddToImage({full_image.Data()});
    }
  }
  if (weight_image) {
    for (size_t i = 0; i != full_image.Size(); ++i) {
      if ((*weight_image)[i] != 0.0)
        full_image[i] /= (*weight_image)[i];
      else
        full_image[i] = 0.0;
    }
  }
  if (type == StitchImageType::kDirty) {
    if (settings.is_dirty_saved) {
      WSCFitsWriter writer(
          context.writer_factory.Create(*facet_group.front(), is_imaginary, false));
      Logger::Debug << "Writing dirty image...\n";
      writer.WriteImage("dirty.fits", full_image);
    }
  }
  if (type == StitchImageType::kFacetPbModel) {
    WSCFitsWriter writer(context.writer_factory.Create(*facet_group.front(), is_imaginary, false));
    Logger::Debug << "Writing facet-corrected primary-beam model image...\n";
    writer.WriteImage("model-fpb.fits", full_image);
  }

  if (type == StitchImageType::kPSF) {
    const ImagingTableEntry& entry = *facet_group.front();
    const bool is_fit_stored = ProcessFullPsf(settings, entry, context.writer_factory, full_image,
                                              context.info_per_channel[entry.outputChannelIndex]);
    if (is_fit_stored) {
      std::lock_guard<std::mutex> lock(context.mutex);
      context.central_psf_index = entry.facetIndex;
    }
  }

  if (type != StitchImageType::kFacetPbModel) {
    const size_t channel_index = facet_group.front()->outputChannelIndex;
    const PolarizationEnum polarization = facet_group.front()->polarization;
    WSCFitsWriter cache_writer =
        context.writer_factory.Create(*facet_group.front(), polarization, false, false);
    image_cache.Store(full_image, cache_writer, polarization, channel_index, is_imaginary);
  }
}

}  // namespace

aocommon::Image CreateFeatheredFacetMask(const schaapcommon::facets::FacetImage& facet_image,
                                         const schaapcommon::facets::Facet& facet,
                                         size_t feather_size) {
  aocommon::Image mask = facet_image.MakeMask();
  const bool needs_padding = facet.GetConvolutionBox() != facet.GetTrimmedBoundingBox();
  size_t left = 0;
  size_t top = 0;
  if (needs_padding) {
    // The convolution box can extend beyond the edges of the image, so its
    // minimum coordinates can be negative. The padding therefore has to be
    // calculated with signed arithmetic: with unsigned arithmetic, a negative
    // minimum coordinate wraps around and no padding is added on the left/top.
    // The tophat kernel would then reach beyond the edge of the mask, which
    // makes the FFT convolution wrap around and contaminate the mask with
    // values from the other side of the facet.
    const int trimmed_min_x = facet.GetTrimmedBoundingBox().Min().x;
    const int trimmed_min_y = facet.GetTrimmedBoundingBox().Min().y;
    const int trimmed_max_x = facet.GetTrimmedBoundingBox().Max().x;
    const int trimmed_max_y = facet.GetTrimmedBoundingBox().Max().y;
    const int convolution_min_x = facet.GetConvolutionBox().Min().x;
    const int convolution_min_y = facet.GetConvolutionBox().Min().y;
    const int convolution_max_x = facet.GetConvolutionBox().Max().x;
    const int convolution_max_y = facet.GetConvolutionBox().Max().y;
    left = std::max<int>(0, trimmed_min_x - convolution_min_x);
    top = std::max<int>(0, trimmed_min_y - convolution_min_y);
    const size_t right = std::max<int>(0, convolution_max_x - trimmed_max_x);
    const size_t bottom = std::max<int>(0, convolution_max_y - trimmed_max_y);
    mask = mask.Pad(left, top, right, bottom);
  }
  tophat_convolution::Convolve(mask, feather_size);
  if (needs_padding) {
    mask = mask.TrimBox(left, top, facet.GetTrimmedBoundingBox().Width(),
                        facet.GetTrimmedBoundingBox().Height());
  }
  // The convolution is done with FFTs, which leave rounding noise of either
  // sign where the mask should be zero. Dividing by the sum of these noise
  // values below would turn pixels that no facet covers into arbitrary
  // values. The smallest real value of the convolved mask is one over the
  // number of pixels of the tophat kernel, which is at least half of this
  // threshold.
  tophat_convolution::RemoveMaskNoise(mask, feather_size);
  return mask;
}

std::unique_ptr<JobResult> FacetStitchJob::Run(JobContext& job_context) {
  const Settings& settings = job_context.settings;
  const ImagingTable& table = table_;
  const StitchImageType type = type_;
  StitchContext context{.settings = settings,
                        .info_per_channel = *info_per_channel_,
                        .writer_factory = writer_factory_};

  Logger::Info << "Stitching facets onto full image...\n";

  StitchExecutionPlan execution_plan;
  const size_t max_parallel_jobs = std::max<size_t>(1, table.SquaredGroupCount());
  execution_plan.cpu_parallelism =
      std::clamp<size_t>(settings.thread_count, size_t{1}, max_parallel_jobs);
  execution_plan.image_slot_bytes = std::max<size_t>(
      sizeof(float), settings.trimmed_image_width * settings.trimmed_image_height * sizeof(float));

  const int64_t available_memory =
      GetAvailableMemory(settings.mem_fraction, settings.abs_mem_limit);
  const int64_t reserve_memory = std::max<int64_t>(kBytesPerGiB, available_memory / 5);
  const int64_t usable_stitch_memory = std::max<int64_t>(
      static_cast<int64_t>(execution_plan.image_slot_bytes), available_memory - reserve_memory);
  execution_plan.total_memory_slots = std::max<size_t>(
      1, static_cast<size_t>(usable_stitch_memory / execution_plan.image_slot_bytes));

  execution_plan.jobs.reserve(table.SquaredGroupCount());
  for (size_t sq_group = 0; sq_group != table.SquaredGroupCount(); ++sq_group) {
    const ImagingTable squared_group = table.GetSquaredGroup(sq_group);
    const bool apply_correction = type != StitchImageType::kPSF &&
                                  type != StitchImageType::kFacetPbModel &&
                                  settings.UseFacetCorrections();
    const bool apply_matrix = apply_correction && settings.polarizations.size() != 1;
    const detail::StitchMemoryModel memory_model{
        settings.trimmed_image_width,
        settings.trimmed_image_height,
        settings.polarizations.size(),
        type,
        apply_matrix,
        settings.GetFeatherSize() != 0 && type != StitchImageType::kFacetPbModel,
        type == StitchImageType::kPSF && settings.is_uv_image_saved};
    const size_t estimated_job_bytes = detail::EstimateStitchJobBytes(memory_model);
    const size_t required_memory_slots =
        std::min(execution_plan.total_memory_slots,
                 detail::CalculateRequiredStitchMemorySlots(estimated_job_bytes,
                                                            execution_plan.image_slot_bytes));
    execution_plan.jobs.emplace_back(StitchSqGroupJob{sq_group, squared_group, type,
                                                      apply_correction, apply_matrix,
                                                      estimated_job_bytes, required_memory_slots});
  }

  detail::MemoryGate memory_gate(execution_plan.total_memory_slots);
  std::optional<schaapcommon::RecursiveFor> recursive_for;
  if (execution_plan.cpu_parallelism > 1 && schaapcommon::RecursiveFor::GetInstance() == nullptr) {
    recursive_for.emplace();
  }
  schaapcommon::StaticFor<size_t> loop;
  loop.ConstrainedRun(
      0, execution_plan.jobs.size(), execution_plan.cpu_parallelism, [&](size_t start, size_t end) {
        for (size_t job_index = start; job_index != end; ++job_index) {
          const StitchSqGroupJob& job = execution_plan.jobs[job_index];
          [[maybe_unused]] detail::MemoryReservation reservation =
              memory_gate.Acquire(job.required_memory_slots);

          StitchSqGroupWorkspace workspace(settings.trimmed_image_width,
                                           settings.trimmed_image_height);
          std::map<size_t, ImagingTable> facets_by_index;
          if (job.apply_matrix) {
            for (size_t facet_index = 0; facet_index != job.squared_group.FacetCount();
                 ++facet_index) {
              const ImagingTable polarized_entries = job.squared_group.GetFacet(facet_index);
              facets_by_index.emplace(polarized_entries.Front().facetIndex, polarized_entries);
            }
          }

          for (const ImagingTable::Group& facet_group : job.squared_group.FacetGroups()) {
            if (job.type == StitchImageType::kPSF &&
                facet_group.front()->polarization != *settings.polarizations.begin()) {
              continue;
            }
            const size_t image_count = facet_group.front()->imageCount;
            for (size_t image_index = 0; image_index != image_count; ++image_index) {
              StitchSingleGroup(facet_group, image_index, *image_cache_, job.type,
                                workspace.full_image, workspace.weight_image, workspace.facet_image,
                                job.apply_correction && !job.apply_matrix, facets_by_index,
                                context);
            }
          }
        }
      });

  auto result = std::make_unique<Result>();
  result->central_psf_index = context.central_psf_index;
  return result;
}

}  // namespace wsclean
