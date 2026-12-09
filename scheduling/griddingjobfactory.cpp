#include "griddingjobfactory.h"

#include "../idg/averagebeam.h"
#include "../io/imagefilename.h"

namespace wsclean {

void GriddingJobFactory::AddFacet(std::vector<GriddingJob>& jobs, const ImagingTableEntry& entry,
                                  std::unique_ptr<AverageBeam> average_beam,
                                  std::vector<aocommon::Image>&& model_images) {
  assert(!jobs.empty());  // AddFacet adds a facet to an existing job.

  if (!jobs.front().facets.empty()) {
    // Both the first facet data and the entry should contain a facet, in the
    // same facet group.
    assert(jobs.front().facets.front().facet);
    assert(entry.facet);
    assert(jobs.front().facetGroupIndex == entry.facetGroupIndex);
  }

  double l_shift = l_shift_;
  double m_shift = m_shift_;

  if (entry.facet) {
    l_shift -= entry.centreShiftX * settings_.pixel_scale_x;
    m_shift += entry.centreShiftY * settings_.pixel_scale_y;
  } else {
    assert(entry.facetIndex == 0);
  }
  jobs.back().facets.emplace_back(entry.facetIndex, l_shift, m_shift,
                                  std::move(metadata_cache_[entry.index]), std::move(average_beam),
                                  entry.facet, std::move(model_images));
}

aocommon::PolarizationEnum GriddingJobFactory::DeterminePolarization(
    const ImagingTableEntry& entry) const {
  if (settings_.gridder_type == GridderType::IDG && settings_.polarizations.size() != 1)
    return aocommon::Polarization::FullStokes;
  else
    return entry.polarization;
}

GriddingJob GriddingJobFactory::CreateBase(const ImagingTableEntry& entry,
                                           ImageWeightCache& image_weight_cache, bool is_first_job,
                                           size_t major_iteration) {
  // On the node of its channel, which holds the facet images of the channel.
  GriddingJob job(JobDistribution::ByChannel(entry.outputChannelIndex));

  job.major_iteration = major_iteration;
  job.user_l_shift = l_shift_;
  job.user_m_shift = m_shift_;
  job.image_count = entry.imageCount;
  job.spectral_index_correction = entry.siCorrection;
  job.band_start_frequency = entry.bandStartFrequency;
  job.band_end_frequency = entry.bandEndFrequency;
  job.observationInfo = observation_info_;
  job.is_first_job = is_first_job;
  job.facetGroupIndex = entry.facetGroupIndex;
  job.output_interval_index = entry.outputIntervalIndex;
  job.output_channel_index = entry.outputChannelIndex;
  // The job works on its own copy of the channel info: the main thread keeps
  // updating the central copy while jobs are running. The results are merged
  // back using GriddingJobResult::channel_info.
  job.output_channel_info = (*info_per_channel_)[entry.outputChannelIndex];
  job.msList = ms_helper_.InitializeMsList(entry);
  job.imageWeights = InitializeWeights(settings_, entry, job.msList, image_weight_cache);

  return job;
}

std::vector<GriddingJob> GriddingJobFactory::CreatePsfJobs(const ImagingTable::Group& facet_group,
                                                           ImageWeightCache& image_weight_cache,
                                                           bool combine_facets, bool is_first_job,
                                                           size_t major_iteration) {
  const bool store_imaging_weights = settings_.write_imaging_weight_spectrum_column;

  std::vector<GriddingJob> jobs;
  jobs.reserve(combine_facets ? 1 : facet_group.size());

  for (const std::shared_ptr<ImagingTableEntry>& entry : facet_group) {
    // During PSF imaging, the average beam will never exist, so it is not
    // necessary to set the average beam in the job.
    if (jobs.empty() || !combine_facets) {
      GriddingJob job = CreateBase(*entry, image_weight_cache, is_first_job, major_iteration);
      job.operation = GriddingJob::Invert;
      job.image_psf = true;
      job.polarization = entry->polarization;
      job.subtractModel = false;
      job.storeImagingWeights = store_imaging_weights;
      jobs.push_back(std::move(job));
    }
    AddFacet(jobs, *entry);

    is_first_job = false;
  }

  return jobs;
}

std::vector<GriddingJob> GriddingJobFactory::CreateInvertJobs(
    const ImagingTable::Group& facet_group, ImageWeightCache& image_weight_cache,
    bool combine_facets, bool is_first_job, bool is_first_inversion,
    std::vector<std::unique_ptr<AverageBeam>>&& average_beams, size_t major_iteration,
    bool update_beam_info) {
  assert(average_beams.empty() || average_beams.size() == facet_group.size());

  std::vector<GriddingJob> jobs;
  jobs.reserve(combine_facets ? 1 : facet_group.size());

  for (std::size_t i = 0; i < facet_group.size(); ++i) {
    const ImagingTableEntry& entry = *facet_group[i];

    if (jobs.empty() || !combine_facets) {
      GriddingJob job = CreateBase(entry, image_weight_cache, is_first_job, major_iteration);

      job.operation = GriddingJob::Invert;
      job.image_psf = false;
      job.polarization = DeterminePolarization(entry);
      job.subtractModel =
          !is_first_inversion || settings_.subtract_model || settings_.continued_run;
      job.storeImagingWeights =
          is_first_inversion && settings_.write_imaging_weight_spectrum_column;
      job.update_beam_info = update_beam_info;
      job.is_first_inversion = is_first_inversion;
      jobs.push_back(std::move(job));
    }

    std::unique_ptr<AverageBeam> average_beam;
    if (!average_beams.empty()) average_beam = std::move(average_beams[i]);
    AddFacet(jobs, entry, std::move(average_beam));

    is_first_job = false;
  }

  return jobs;
}

std::vector<GriddingJob> GriddingJobFactory::CreatePredictJobs(
    const ImagingTable::Group& facet_group, ImageWeightCache& image_weight_cache,
    bool combine_facets, std::vector<std::vector<aocommon::Image>>&& model_images,
    std::vector<std::unique_ptr<AverageBeam>>&& average_beams, size_t major_iteration) {
  assert(model_images.size() == facet_group.size());
  assert(average_beams.empty() || average_beams.size() == facet_group.size());

  std::vector<GriddingJob> jobs;
  jobs.reserve(combine_facets ? 1 : facet_group.size());

  for (std::size_t i = 0; i < facet_group.size(); ++i) {
    const ImagingTableEntry& entry = *facet_group[i];

    if (jobs.empty() || !combine_facets) {
      GriddingJob job = CreateBase(entry, image_weight_cache, false, major_iteration);
      job.operation = GriddingJob::Predict;
      job.image_psf = false;
      job.polarization = DeterminePolarization(entry);
      job.subtractModel = false;
      job.storeImagingWeights = false;
      jobs.push_back(std::move(job));
    }

    std::unique_ptr<AverageBeam> average_beam;
    if (!average_beams.empty()) average_beam = std::move(average_beams[i]);
    AddFacet(jobs, entry, std::move(average_beam), std::move(model_images[i]));
  }

  return jobs;
}

}  // namespace wsclean
