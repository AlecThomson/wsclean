#include "wsclean.h"

#include "../io/facetreader.h"
#include "../io/imagecaches.h"
#include "../io/imagefilename.h"
#include "../io/imageweightcache.h"
#include "../io/wscfitswriter.h"

#include "../scheduling/jobscheduler.h"

#include "jobs/channelresetmodelcolumnsjob.h"
#include "jobs/deconvolutionjob.h"
#include "jobs/facetpartitionjob.h"
#include "jobs/facetstitchjob.h"
#include "jobs/loadexistingimagesjob.h"
#include "jobs/mfsimagesjob.h"
#include "jobs/primarybeamjob.h"
#include "jobs/reorderjob.h"
#include "jobs/resetmodelcolumnsjob.h"
#include "jobs/restoreimagesjob.h"
#include "jobs/sourcelistjob.h"
#include "jobs/weightgriddingjob.h"
#include "jobs/writeimagesjob.h"

#include "../system/application.h"

#include "../structures/facetutil.h"
#include "../structures/msselection.h"
#include "../structures/primarybeam.h"

#include <radler/radler.h>

#include "../idg/averagebeam.h"
#include "../idg/idgmsgridder.h"

#include "../math/polarizationframe.h"
#include "../math/renderer.h"
#include "../math/tophatconvolution.h"
#include "../math/subpixelrenderer.h"

#include "../model/model.h"

#include "../msproviders/contiguousms.h"
#include "../msproviders/msdatadescription.h"

#include <aocommon/fits/fitswriter.h>
#include <aocommon/image.h>
#include <aocommon/logger.h>
#include <aocommon/imagecoordinates.h>
#include <aocommon/radeccoord.h>
#include <aocommon/uvector.h>
#include <aocommon/units/angle.h>

#include <schaapcommon/fitters/nlplfitter.h>

#include <fftw3.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <ranges>

#ifdef __GLIBC__
#include <malloc.h>
#endif

using aocommon::CoordinateSystem;
using aocommon::Image;
using aocommon::Logger;
using aocommon::Polarization;
using aocommon::units::Angle;

namespace wsclean {

namespace {
void StartJobSchedulerForFacetGroup(Settings settings, JobScheduler* job_scheduler,
                                    GriddingJob::Operation operation, size_t num_facets,
                                    size_t num_writer_locks) {
  job_scheduler->Start(num_writer_locks, NParallelGriddingJobs(settings, operation, num_facets));
}

void StartJobSchedulerForFacetGroups(ImagingTable::Groups facet_groups, Settings settings,
                                     JobScheduler* job_scheduler, GriddingJob::Operation operation,
                                     size_t num_writer_locks = 0) {
  // facet_groups can be empty: e.g. with -pol xy,yx and without
  // -join-polarizations, each polarization is a separate independent group,
  // while some callers iterate over all polarizations.
  const size_t num_facets = facet_groups.empty() ? 0 : facet_groups[0].size();
  if (settings.compound_jobs) {
    for (size_t i = 1; i < facet_groups.size(); ++i) {
      if (facet_groups[i].size() > num_facets) {
        throw std::runtime_error(
            "Compound jobs can't handle multiple facet groups with differing facet count.");
      }
    }
  }
  job_scheduler->Start(num_writer_locks, NParallelGriddingJobs(settings, operation, num_facets));
}

// Top-level jobs (e.g. reordering or deconvolution) run one at a time, so that
// the one job that runs gets all the threads.
constexpr size_t kNParallelTopLevelJobs = 1;

ImagingTable::Groups FilterGroupsForPolarization(ImagingTable::Groups groups,
                                                 Polarization polarization) {
  std::ranges::filter_view filtered_view(groups, [polarization](const ImagingTable::Group& group) {
    return !group.empty() && group.front()->polarization == polarization;
  });
  return ImagingTable::Groups(filtered_view.begin(), filtered_view.end());
}
}  // namespace

WSClean::WSClean()
    : _globalSelection(),
      is_first_inversion_job_(true),
      _majorIterationNr(0),
      psf_images_(),
      _modelImages(),
      residual_images_(),
      _deconvolution(),
      _ddPsfCount(0),
      _lastStartTime(0.0) {}

WSClean::~WSClean() = default;

std::unique_ptr<JobScheduler> WSClean::MakeJobScheduler() {
  std::unique_ptr<JobScheduler> scheduler = JobScheduler::Make(_settings);
  scheduler->SetMetrics(&job_metrics_);
  return scheduler;
}

void WSClean::StartTopLevelJobs() {
  constexpr size_t kNWriterGroups = 0;
  job_scheduler_->Start(kNWriterGroups, kNParallelTopLevelJobs);
}

template <typename JobT>
std::unique_ptr<typename std::decay_t<JobT>::Result> WSClean::RunJobAndWait(JobT&& job) {
  using ResultT = typename std::decay_t<JobT>::Result;
  StartTopLevelJobs();
  // Not the typed JobScheduler::Run(): its callback only gets a reference to the
  // result, which is returned here after Finish().
  std::unique_ptr<JobResult> result;
  job_scheduler_->Run(
      std::make_unique<std::decay_t<JobT>>(std::forward<JobT>(job)),
      [&result](std::unique_ptr<JobResult> job_result) { result = std::move(job_result); });
  job_scheduler_->Finish();
  assert(dynamic_cast<ResultT*>(result.get()));
  return std::unique_ptr<ResultT>(static_cast<ResultT*>(result.release()));
}

void WSClean::Reorder(bool is_predict_mode) {
  if (!ReorderJob::IsNeeded(_settings, is_predict_mode)) return;
  if (!_settings.distributed_reorder) {
    RunJobAndWait(ReorderJob(*_msHelper, _imagingTable, is_predict_mode));
    return;
  }
  std::vector<ReorderPieceJob> jobs =
      ReorderPieceJob::Make(_settings, *_msHelper, _imagingTable, is_predict_mode);
  // Reordering is mostly reading and writing, so each node runs as many pieces at once as it has
  // threads.
  constexpr size_t kNWriterGroups = 0;
  job_scheduler_->Start(kNWriterGroups,
                        std::max<size_t>(1, std::min(_settings.thread_count, jobs.size())));
  for (ReorderPieceJob& job : jobs) {
    job_scheduler_->Run(std::move(job), [](ReorderPieceJob::Result&) {});
  }
  job_scheduler_->Finish();
}

void WSClean::ResetModelColumns(const ImagingTable::Groups& facet_groups) {
  if (!ChannelResetModelColumnsJob::IsPossible(*_msHelper, facet_groups)) {
    RunJobAndWait(ResetModelColumnsJob(*_msHelper, facet_groups));
    return;
  }
  StartTopLevelJobs();
  for (ChannelResetModelColumnsJob& job :
       ChannelResetModelColumnsJob::Make(*_msHelper, facet_groups)) {
    job_scheduler_->Run(std::move(job), [](ChannelResetModelColumnsJob::Result&) {});
  }
  job_scheduler_->Finish();
}

void WSClean::InitializeMfWeights() {
  std::vector<WeightGriddingJob> jobs =
      MakeMfWeightGriddingJobs(_settings, _imagingTable, *_imageWeightCache, *_msHelper);
  std::vector<std::unique_ptr<ImageWeights>> weights(jobs.size());
  StartTopLevelJobs();
  for (size_t index = 0; index != jobs.size(); ++index) {
    job_scheduler_->Run(std::move(jobs[index]),
                        [&weights, index](WeightGriddingJob::Result& result) {
                          weights[index] = std::move(result.weights);
                        });
  }
  job_scheduler_->Finish();
  FinishMfWeights(_settings, std::move(weights), *_imageWeightCache);
}

void WSClean::loadExistingImages(LoadExistingImagesJob::Kind kind,
                                 std::vector<ImagingTableEntry*> entries) {
  CachedImageSet& image_cache =
      kind == LoadExistingImagesJob::Kind::kPsf ? *psf_images_ : *residual_images_;
  const std::unique_ptr<LoadExistingImagesJob::Result> result = RunJobAndWait(LoadExistingImagesJob(
      kind, std::move(entries), image_cache, _infoPerChannel, FitsWriterFactory()));
  if (result->central_psf_index) {
    _infoForMFS.centralPsfIndex = *result->central_psf_index;
  }
}

void WSClean::storeAverageBeam(const ImagingTableEntry& entry,
                               std::unique_ptr<AverageBeam>& averageBeam) {
  if (averageBeam) {
    _scalarBeamImages.SetWSCFitsWriter(createWSCFitsWriter(entry, false, false));
    _matrixBeamImages.SetWSCFitsWriter(createWSCFitsWriter(entry, false, false));
    averageBeam->Store(_scalarBeamImages, _matrixBeamImages, entry.outputChannelIndex);
  }
}

void WSClean::ImagePsf(ImagingTable::Group&& facet_group) {
  std::vector<GriddingJob> jobs =
      _griddingJobFactory->CreatePsfJobs(facet_group, *_imageWeightCache, _settings.compound_jobs,
                                         is_first_inversion_job_, _majorIterationNr);

  if (!_settings.compound_jobs) {
    for (size_t i = 0; i < facet_group.size(); ++i) {
      Logger::Info.Flush();
      Logger::Info << " == Constructing PSF ==\n";

      job_scheduler_->Run(std::move(jobs[i]),
                          [this, entry = facet_group[i]](GriddingJobResult& result) {
                            ImagePsfCallback({std::move(entry)}, result);
                          });
    }
  } else {
    assert(jobs.size() == 1 && jobs.front().facets.size() == facet_group.size());

    Logger::Info.Flush();
    Logger::Info << " == Constructing PSF group ==\n";

    job_scheduler_->Run(std::move(jobs.front()),
                        [this, facet_group = std::move(facet_group)](GriddingJobResult& result) {
                          ImagePsfCallback(std::move(facet_group), result);
                        });
  }
}

void WSClean::ImagePsfCallback(ImagingTable::Group facet_group, GriddingJobResult& result) {
  assert(facet_group.size() == result.facets.size());

  MergeChannelInfo(facet_group, result);
  const OutputChannelInfo& channel_info = _infoPerChannel[facet_group.front()->outputChannelIndex];
  _lastStartTime = result.start_time;

  if (result.overrides_beam_info) {
    _infoForMFS.centralPsfIndex = channel_info.centralPsfIndex;
  }

  for (size_t i = 0; i < facet_group.size(); ++i) {
    ImagingTableEntry& entry = *facet_group[i];
    GriddingJobResult::FacetData& facet_result = result.facets[i];

    entry.imageWeight = facet_result.imageWeight;
    entry.normalizationFactor = facet_result.normalizationFactor;

    _griddingJobFactory->SetMetaDataCacheEntry(entry, std::move(facet_result.cache));
  }
}

void WSClean::MergeChannelInfo(const ImagingTable::Group& facet_group,
                               const GriddingJobResult& result) {
  std::vector<size_t> facet_indices;
  facet_indices.reserve(facet_group.size());
  for (const std::shared_ptr<ImagingTableEntry>& entry : facet_group) {
    facet_indices.push_back(entry->facetIndex);
  }
  _infoPerChannel[facet_group.front()->outputChannelIndex].Merge(
      result.channel_info, facet_indices, facet_group.front()->isDdPsf, result.overrides_beam_info);
}

void WSClean::stitchFacets(const ImagingTable& table, CachedImageSet& image_cache,
                           StitchImageType type) {
  if (_facetCount == 0) return;

  if (type == StitchImageType::kDirty) {
    // The model images are initialized along with the first residual images.
    for (const ImagingTable::Group& facet_group : table.FacetGroups()) {
      initializeModelImages(_facetCount, *facet_group.front(), facet_group.front()->polarization,
                            table.MaxFacetGroupIndex());
    }
  }

  const std::unique_ptr<FacetStitchJob::Result> result =
      RunJobAndWait(FacetStitchJob(table, image_cache, type, _infoPerChannel, FitsWriterFactory()));
  if (result->central_psf_index) {
    _infoForMFS.centralPsfIndex = *result->central_psf_index;
  }
}

void WSClean::ImageMain(ImagingTable::Group& facet_group, bool isFirstInversion,
                        bool updateBeamInfo) {
  std::vector<std::unique_ptr<AverageBeam>> average_beams;
  if (!isFirstInversion && _settings.GriddingUsesATerms()) {
    average_beams.reserve(facet_group.size());
    for (const std::shared_ptr<ImagingTableEntry>& entry : facet_group) {
      average_beams.push_back(
          AverageBeam::Load(_scalarBeamImages, _matrixBeamImages, entry->outputChannelIndex));
    }
  }

  std::vector<GriddingJob> jobs = _griddingJobFactory->CreateInvertJobs(
      facet_group, *_imageWeightCache, _settings.compound_jobs, is_first_inversion_job_,
      isFirstInversion, std::move(average_beams), _majorIterationNr, updateBeamInfo);

  if (!_settings.compound_jobs) {
    for (size_t i = 0; i < facet_group.size(); ++i) {
      Logger::Info.Flush();
      Logger::Info << " == Constructing image ==\n";

      job_scheduler_->Run(std::move(jobs[i]), [this, entry = facet_group[i],
                                               isFirstInversion](GriddingJobResult& result) {
        ImageMainCallback({entry}, result, isFirstInversion);
      });
    }
  } else {
    assert(jobs.size() == 1 && jobs.front().facets.size() == facet_group.size());

    Logger::Info.Flush();
    Logger::Info << " == Constructing image group ==\n";

    // Copy 'facet_group' by value into the callback function, and then
    // move that value when invoking ImageMainCallback.
    job_scheduler_->Run(std::move(jobs.front()),
                        [this, facet_group, isFirstInversion](GriddingJobResult& result) {
                          ImageMainCallback(std::move(facet_group), result, isFirstInversion);
                        });
  }

  is_first_inversion_job_ = false;
}

void WSClean::ImageMainCallback(ImagingTable::Group facet_group, GriddingJobResult& result,
                                bool isFirstInversion) {
  assert(facet_group.size() == result.facets.size());

  MergeChannelInfo(facet_group, result);
  _lastStartTime = result.start_time;

  for (size_t i = 0; i < facet_group.size(); ++i) {
    ImagingTableEntry& entry = *facet_group[i];
    GriddingJobResult::FacetData& facet_result = result.facets[i];

    entry.imageWeight = facet_result.imageWeight;
    entry.normalizationFactor = facet_result.normalizationFactor;
    _griddingJobFactory->SetMetaDataCacheEntry(entry, std::move(facet_result.cache));

    storeAverageBeam(entry, facet_result.averageBeam);

    if (isFirstInversion && _settings.GriddingUsesATerms()) {
      Logger::Info << "Writing IDG beam image...\n";
      ImageFilename imageName(entry.outputChannelIndex, entry.outputIntervalIndex);
      if (!facet_result.averageBeam || facet_result.averageBeam->Empty()) {
        throw std::runtime_error(
            "Trying to write the IDG beam while the beam has not been computed "
            "yet.");
      }
      IdgMsGridder::SaveBeamImage(entry, imageName, _settings, _observationInfo.phaseCentreRA,
                                  _observationInfo.phaseCentreDec, _l_shift, _m_shift,
                                  *facet_result.averageBeam);
    }
  }
}

void WSClean::Predict(const ImagingTable::Group& facet_group) {
  const bool is_full_stokes =
      _settings.gridder_type == GridderType::IDG && _settings.polarizations.size() != 1;
  std::vector<std::vector<Image>> model_images;
  std::vector<std::unique_ptr<AverageBeam>> average_beams;
  model_images.reserve(facet_group.size());
  average_beams.reserve(facet_group.size());

  for (const std::shared_ptr<ImagingTableEntry>& entry : facet_group) {
    Logger::Info.Flush();
    Logger::Info << " == Converting model image to visibilities ==\n";

    size_t width;
    size_t height;
    if (entry->facet) {
      width = entry->facet->GetTrimmedBoundingBox().Width();
      height = entry->facet->GetTrimmedBoundingBox().Height();
    } else {
      width = _settings.trimmed_image_width;
      height = _settings.trimmed_image_height;
    }

    std::vector<Polarization> polarizations;
    if (is_full_stokes)
      polarizations.assign(_settings.polarizations.begin(), _settings.polarizations.end());
    else
      polarizations = {entry->polarization};

    std::vector<Image> entry_model_images;
    entry_model_images.reserve(polarizations.size());
    for (Polarization& polarization : polarizations) {
      entry_model_images.emplace_back(width, height);
      bool is_yx = polarization == Polarization::YX;
      const Polarization loadPol = is_yx ? Polarization::XY : polarization;
      _modelImages.LoadFacet(entry_model_images.back().Data(), loadPol, entry->outputChannelIndex,
                             entry->facetIndex, entry->facet.get(), false);
      if (IsLinearAndComplex(polarization)) {  // XY or YX
        entry_model_images.emplace_back(width, height);
        // YX is never stored: it is always combined with XY and stored as XY
        _modelImages.LoadFacet(entry_model_images.back().Data(), Polarization::XY,
                               entry->outputChannelIndex, entry->facetIndex, entry->facet.get(),
                               true);
        if (is_yx) {
          for (float& v : entry_model_images.back()) v = -v;
        }
      }
    }
    model_images.push_back(std::move(entry_model_images));

    average_beams.push_back(
        AverageBeam::Load(_scalarBeamImages, _matrixBeamImages, entry->outputChannelIndex));
  }

  std::vector<GriddingJob> jobs = _griddingJobFactory->CreatePredictJobs(
      facet_group, *_imageWeightCache, _settings.compound_jobs, std::move(model_images),
      std::move(average_beams), _majorIterationNr);

  if (!_settings.compound_jobs) {
    assert(jobs.size() == facet_group.size());
    for (size_t i = 0; i < facet_group.size(); ++i) {
      job_scheduler_->Run(
          std::move(jobs[i]), [this, entry = facet_group[i]](GriddingJobResult& result) {
            GriddingJobResult::FacetData& facet_result = result.facets.front();
            _griddingJobFactory->SetMetaDataCacheEntry(*entry, std::move(facet_result.cache));
          });
    }
  } else {
    assert(jobs.size() == 1 && jobs.front().facets.size() == facet_group.size());

    job_scheduler_->Run(std::move(jobs.front()), [this, facet_group](GriddingJobResult& result) {
      assert(facet_group.size() == result.facets.size());

      for (size_t i = 0; i < facet_group.size(); ++i) {
        _griddingJobFactory->SetMetaDataCacheEntry(*facet_group[i],
                                                   std::move(result.facets[i].cache));
      }
    });
  }
}

ObservationInfo WSClean::getObservationInfo() const {
  if (in_memory_data_.empty()) {
    casacore::MeasurementSet ms(_settings.filenames[0]);
    return ReadObservationInfo(ms, _settings.field_ids[0]);
  } else {
    ObservationInfo observation;
    observation.fieldName = in_memory_data_[0]->field_name;
    observation.observer = in_memory_data_[0]->observer;
    observation.phaseCentreDec = in_memory_data_[0]->phase_centre_dec;
    observation.phaseCentreRA = in_memory_data_[0]->phase_centre_ra;
    observation.telescopeName = in_memory_data_[0]->telescope_name;
    return observation;
  }
}

std::pair<double, double> WSClean::getLMShift() const {
  double l_shift = 0.0;
  double m_shift = 0.0;
  if (_settings.has_shift) {
    aocommon::ImageCoordinates::RaDecToLM(_settings.shift_ra, _settings.shift_dec,
                                          _observationInfo.phaseCentreRA,
                                          _observationInfo.phaseCentreDec, l_shift, m_shift);
  }
  return std::make_pair(l_shift, m_shift);
}

std::pair<double, double> WSClean::GetPolarizationReference() const {
  if (_settings.pol_ref_direction) return *_settings.pol_ref_direction;
  if (!in_memory_data_.empty()) {
    throw std::runtime_error(
        "Correcting the polarization angles of in-memory data requires -pol-ref-direction.");
  }

  // Q and U of data with different directions are in different frames, and can't be corrected with
  // a single rotation after they have been imaged together. Close to the poles, a small distance
  // can still be a large rotation, so check both.
  constexpr double kMaxDistance = M_PI / (180.0 * 60.0);
  constexpr double kMaxRotation = 0.1 * M_PI / 180.0;
  std::optional<std::pair<double, double>> reference;
  for (const std::string& filename : _settings.filenames) {
    casacore::MeasurementSet ms(filename);
    std::vector<size_t> field_ids = _settings.field_ids;
    if (field_ids.front() == MSSelection::kAllFields) {
      field_ids.resize(ms.field().nrow());
      std::iota(field_ids.begin(), field_ids.end(), 0);
    }
    for (size_t field_id : field_ids) {
      const std::pair<double, double> direction = ReadDelayDirection(ms, field_id);
      if (!reference) {
        reference = direction;
      } else if (aocommon::ImageCoordinates::AngularDistance(reference->first, reference->second,
                                                             direction.first,
                                                             direction.second) > kMaxDistance ||
                 std::abs(math::PolarizationFrameAngle(direction.first, direction.second,
                                                       reference->first, reference->second)) >
                     kMaxRotation) {
        throw std::runtime_error(
            "The measurement sets or fields have different directions in DELAY_DIR. If their Q and "
            "U are nevertheless all referenced to north at one direction, specify that direction "
            "with -pol-ref-direction. Otherwise, their polarization angles can't be corrected "
            "after imaging them together.");
      }
    }
  }
  return *reference;
}

void WSClean::RunClean() {
  _observationInfo = getObservationInfo();
  std::tie(_l_shift, _m_shift) = getLMShift();
  if (_settings.correct_pa) {
    std::tie(_observationInfo.polRefRA, _observationInfo.polRefDec) = GetPolarizationReference();
    Logger::Info << "Stokes Q and U are referenced to north at "
                 << aocommon::RaDecCoord::RaDecToString(_observationInfo.polRefRA,
                                                        _observationInfo.polRefDec)
                 << ", and will be rotated to north at each pixel.\n";
    if (_settings.apply_primary_beam || _settings.apply_facet_beam ||
        _settings.GriddingUsesATerms()) {
      Logger::Warn << "Warning: -correct-pa is combined with a beam correction. This is only valid "
                      "if the beam does not already set the polarization frame at each pixel, as "
                      "it does for phased arrays.\n";
    }
  }

  const bool make_square =
      _settings.gridder_type == GridderType::IDG || _settings.gridder_type == GridderType::FacetIDG;
  std::vector<std::shared_ptr<schaapcommon::facets::Facet>> facets = FacetReader::ReadFacets(
      _settings.facet_region_filename, _settings.trimmed_image_width,
      _settings.trimmed_image_height, _settings.pixel_scale_x, _settings.pixel_scale_y,
      _observationInfo.phaseCentreRA, _observationInfo.phaseCentreDec, _l_shift, _m_shift,
      _settings.image_padding, make_square, _settings.GetFeatherSize());
  _facetCount = facets.size();

  std::vector<std::shared_ptr<schaapcommon::facets::Facet>> dd_psfs;
  if (_settings.dd_psf_grid_width > 1 || _settings.dd_psf_grid_height > 1) {
    const schaapcommon::facets::Facet::InitializationData facet_data =
        CreateFacetInitializationData(_settings.trimmed_image_width, _settings.trimmed_image_height,
                                      _settings.pixel_scale_x, _settings.pixel_scale_y,
                                      _observationInfo.phaseCentreRA,
                                      _observationInfo.phaseCentreDec, _l_shift, _m_shift,
                                      _settings.image_padding, make_square, 0);
    dd_psfs =
        CreateFacetGrid(facet_data, _settings.dd_psf_grid_width, _settings.dd_psf_grid_height);
  }
  _ddPsfCount = dd_psfs.size();

  schaapcommon::facets::PixelPosition centerPixel(_settings.trimmed_image_width / 2,
                                                  _settings.trimmed_image_height / 2);
  const bool hasCenter = std::any_of(
      facets.begin(), facets.end(),
      [&centerPixel](const std::shared_ptr<schaapcommon::facets::Facet>& facet) {
        // Point-in-poly test only evaluated if bounding box does
        // contain the centerPixel
        return facet->GetTrimmedBoundingBox().Contains(centerPixel) && facet->Contains(centerPixel);
      });

  // FIXME: raise warning if facets do not cover the entire image, see AST-429

  // Center pixel should be present in one of the facets for the deconvolution
  if (!facets.empty() && _settings.deconvolution_iteration_count > 0 && !hasCenter) {
    throw std::runtime_error(
        "The center pixel of the full image is not found in one of the facets. "
        "Make sure your facet file defines a facet that covers the center "
        "pixel of the main image.");
  }

  MSSelection fullSelection = _settings.GetMSSelection();

  for (size_t intervalIndex = 0; intervalIndex != _settings.intervals_out; ++intervalIndex) {
    makeImagingTable(intervalIndex);
    if (!facets.empty()) updateFacetsInImagingTable(facets, false);
    if (!dd_psfs.empty()) updateFacetsInImagingTable(dd_psfs, true);

    _globalSelection = selectInterval(fullSelection, intervalIndex);

    _msHelper = std::make_unique<MsHelper>(_settings, _globalSelection, _msBands);
    if (!in_memory_data_.empty()) {
      assert(_settings.in_memory_data);
      _msHelper->SetInMemoryData(std::move(in_memory_data_));
    }

    job_scheduler_ = MakeJobScheduler();
    constexpr bool kIsPredictMode = false;
    Reorder(kIsPredictMode);

    _infoPerChannel.assign(
        _settings.channels_out,
        OutputChannelInfo(std::max<size_t>(1, _facetCount), std::max<size_t>(1, _ddPsfCount)));

    _imageWeightCache = createWeightCache();

    if (_settings.mf_weighting) {
      InitializeMfWeights();
    }
    _griddingJobFactory = std::make_unique<GriddingJobFactory>(
        *_msHelper, _settings, _observationInfo, _l_shift, _m_shift, _imagingTable.EntryCount(),
        &_infoPerChannel);
    std::unique_ptr<PrimaryBeam> primaryBeam;
    for (size_t groupIndex = 0; groupIndex != _imagingTable.IndependentGroupCount(); ++groupIndex) {
      ImagingTable group = _imagingTable.GetIndependentGroup(groupIndex);
      runIndependentGroup(group, primaryBeam);
    }

    if (_settings.channels_out > 1) {
      _infoForMFS =
          RunJobAndWait(MfsImagesJob(intervalIndex, _infoPerChannel, _infoForMFS, _ddPsfCount))
              ->info_for_mfs;
    }

    // The MFS and beam-corrected images are made from the channel images, so rotate only once all
    // images have been written.
    if (_settings.correct_pa) math::CorrectPolarizationAngles(_settings, intervalIndex);

    // The PSF and residual caches are owned by the job scheduler.
    psf_images_ = nullptr;
    residual_images_ = nullptr;
    job_scheduler_.reset();
    _griddingJobFactory.reset();
    // Resetting the MsHelper will destroy its reordered ms handles and
    // thereby clear the temporary files if -save-reordered is not present.
    _msHelper.reset();
  }
  job_metrics_.LogStatistics();
}

std::unique_ptr<ImageWeightCache> WSClean::createWeightCache() {
  std::unique_ptr<ImageWeightCache> cache(new ImageWeightCache(
      _settings.weight_mode, _settings.padded_image_width, _settings.padded_image_height,
      _settings.pixel_scale_x, _settings.pixel_scale_y, _settings.min_uv_in_lambda,
      _settings.max_uv_in_lambda, _settings.rank_filter_level, _settings.rank_filter_size,
      _settings.use_weights_as_taper));
  cache->SetTaperInfo(_settings.gaussian_taper_beam_size, _settings.tukey_taper_in_lambda,
                      _settings.tukey_inner_taper_in_lambda, _settings.edge_taper_in_lambda,
                      _settings.edge_tukey_taper_in_lambda);
  return cache;
}

void WSClean::RunPredict() {
  // When facets are used, the imaging table needs the number of facets, and the
  // facets need the image size and pixel scale of the input fits file. We
  // therefore use this approach:
  // 1. Read the image size and pixel scale from the input fits file of the
  //    first polarization and output channel, which is the first imaging table
  //    entry. This way, the user does not have to specify these values on the
  //    command line.
  // 2. In the first interval loop iteration, update the settings using the
  //    values from the input fits file. In subsequent iterations, check if the
  //    image size and pixel scale match the existing settings.
  // 3. In the first interval loop iteration, create the facets using the new
  //    settings and store their number in _facetCount. Facets that fall
  //    outside the image are left out. In subsequent iterations, the settings
  //    do not change so recreating the facets is not needed.
  // 4. Create the imaging table using _facetCount and set the facet index in
  //    the imaging table entries. Each interval loop iteration creates a new
  //    imaging table.
  // 5. Set the facets and related properties in the imaging table entries,
  //    using the facet index in the entries.

  assert(!_deconvolution.has_value());
  _observationInfo = getObservationInfo();
  std::vector<std::shared_ptr<schaapcommon::facets::Facet>> facets;
  _facetCount = FacetReader::CountFacets(_settings.facet_region_filename);
  std::tie(_l_shift, _m_shift) = getLMShift();

  MSSelection fullSelection = _settings.GetMSSelection();

  for (size_t intervalIndex = 0; intervalIndex != _settings.intervals_out; ++intervalIndex) {
    if (_facetCount != 0) {
      const std::string prefix = ImageFilename::GetPrefix(
          _settings, *_settings.polarizations.begin(), 0, intervalIndex, false);
      aocommon::FitsReader reader(prefix + PredictModelFileSuffix());
      overrideImageSettings(reader);
      if (intervalIndex == 0) {
        const bool make_square = _settings.gridder_type == GridderType::IDG ||
                                 _settings.gridder_type == GridderType::FacetIDG;
        facets = FacetReader::ReadFacets(
            _settings.facet_region_filename, _settings.trimmed_image_width,
            _settings.trimmed_image_height, _settings.pixel_scale_x, _settings.pixel_scale_y,
            _observationInfo.phaseCentreRA, _observationInfo.phaseCentreDec, _l_shift, _m_shift,
            _settings.image_padding, make_square, _settings.GetFeatherSize());
        // ReadFacets() leaves out the facets that fall outside the image.
        _facetCount = facets.size();

        // FIXME: raise warning if facets do not cover the entire image, see
        // AST-429
      }
    }

    makeImagingTable(intervalIndex);
    _globalSelection = selectInterval(fullSelection, intervalIndex);

    _infoPerChannel.assign(_settings.channels_out,
                           OutputChannelInfo(std::max<size_t>(1, _facetCount), 0));

    _msHelper = std::make_unique<MsHelper>(_settings, _globalSelection, _msBands);
    job_scheduler_ = MakeJobScheduler();
    constexpr bool kIsPredictMode = true;
    Reorder(kIsPredictMode);

    _griddingJobFactory = std::make_unique<GriddingJobFactory>(
        *_msHelper, _settings, _observationInfo, _l_shift, _m_shift, _imagingTable.EntryCount(),
        &_infoPerChannel);

    if (_facetCount != 0) {
      if (!_settings.selected_facets.empty()) applyFacetSelection(facets);
      updateFacetsInImagingTable(facets, false);
    }

    if (_settings.mf_weighting && !_imageWeightCache) {
      // The weights need the image size and pixel scale, which in prediction mode come from the
      // model image.
      InitializePredictImageSettings();
      _imageWeightCache = createWeightCache();
      InitializeMfWeights();
    }
    predictGroup(_imagingTable);
    // The PSF and residual caches are owned by the job scheduler.
    psf_images_ = nullptr;
    residual_images_ = nullptr;
    job_scheduler_.reset();
  }
  job_metrics_.LogStatistics();
}

void WSClean::DrawModel() {
  double phase_centre_ra = 0.0;
  double phase_centre_dec = 0.0;
  double l_shift = 0.0;
  double m_shift = 0.0;

  if (_settings.use_manual_phase_centre) {
    phase_centre_ra = _settings.drawn_phase_centre_ra;
    phase_centre_dec = _settings.drawn_phase_centre_dec;
  } else if (_settings.filenames.size() != 0) {
    _observationInfo = getObservationInfo();
    phase_centre_ra = _observationInfo.phaseCentreRA;
    phase_centre_dec = _observationInfo.phaseCentreDec;

    std::tie(l_shift, m_shift) = getLMShift();
  } else {
    throw std::runtime_error("No phase centre is provided.");
  }

  CoordinateSystem cs;
  cs.width = _settings.trimmed_image_width;
  cs.height = _settings.trimmed_image_height;
  cs.ra = phase_centre_ra;
  cs.dec = phase_centre_dec;
  cs.dl = _settings.pixel_scale_x;
  cs.dm = _settings.pixel_scale_y;
  cs.l_shift = l_shift;
  cs.m_shift = m_shift;

  fftwf_make_planner_thread_safe();

  std::vector<Image> images = math::RenderSubPixelModel(
      _settings.input_sky_model_filename, cs, _settings.drawn_sky_model_frequency,
      _settings.drawn_sky_model_bandwidth, _settings.sinc_window_size,
      _settings.drawn_spectral_term_count, _settings.mem_fraction, _settings.abs_mem_limit);

  for (size_t image_index = 0; image_index < images.size(); ++image_index) {
    std::string fits_filename = _settings.prefix_name;
    fits_filename += "-term-" + std::to_string(image_index) + ".fits";

    aocommon::FitsWriter fits_writer;
    fits_writer.SetImageDimensions(cs.width, cs.height, cs.ra, cs.dec, cs.dl, cs.dm);
    fits_writer.SetPhaseCentreShift(cs.l_shift, cs.m_shift);
    fits_writer.SetFrequency(_settings.drawn_sky_model_frequency,
                             _settings.drawn_sky_model_bandwidth);

    Logger::Info << "Writing sky model image " << fits_filename << "...\n";
    fits_writer.Write(fits_filename, images[image_index].Data());
  }
}

double WSClean::minTheoreticalBeamSize(const ImagingTable& table) const {
  double beam = 0.0;
  for (const ImagingTableEntry& e : table) {
    const OutputChannelInfo& info = _infoPerChannel[e.outputChannelIndex];
    if (std::isfinite(info.theoreticBeamSize) && (info.theoreticBeamSize < beam || beam == 0.0))
      beam = info.theoreticBeamSize;
  }
  return beam;
}

void WSClean::runIndependentGroup(ImagingTable& groupTable,
                                  std::unique_ptr<PrimaryBeam>& primaryBeam) {
  WSCFitsWriter modelWriter(createWSCFitsWriter(groupTable.Front(), false, true));
  _modelImages.Initialize(modelWriter, _settings.polarizations.size(), _settings.channels_out,
                          _facetCount, _settings.prefix_name + "-model");
  WSCFitsWriter writer(createWSCFitsWriter(groupTable.Front(), false, false));

  // The PSF and residual caches belong to the job scheduler, which shares them with the gridding
  // code. They are initialized by whoever uses them first.
  const size_t interval_index = groupTable.Front().outputIntervalIndex;
  residual_images_ =
      job_scheduler_->GetImageCache(ImageCacheRegistry::Kind::kResidual, interval_index,
                                    _facetCount != 0, [&]() { return writer; });
  psf_images_ =
      job_scheduler_->GetImageCache(ImageCacheRegistry::Kind::kPsf, interval_index,
                                    _facetCount != 0 || _ddPsfCount != 0, [&]() { return writer; });

  if (groupTable.Front().polarization == *_settings.polarizations.begin()) {
    const size_t image_count = _ddPsfCount ? _ddPsfCount : _facetCount;
    _scalarBeamImages.Initialize(writer, 1, groupTable.SquaredGroups().size(), image_count,
                                 _settings.prefix_name + "-scalar-beam");
    _matrixBeamImages.Initialize(writer, 2, groupTable.SquaredGroups().size(), image_count,
                                 _settings.prefix_name + "-matrix-beam");
  }

  const bool doMakePSF =
      _settings.deconvolution_iteration_count > 0 || _settings.make_psf || _settings.make_psf_only;
  const bool doMakeDdPsf =
      doMakePSF && (_settings.dd_psf_grid_height > 1 || _settings.dd_psf_grid_width > 1);

  if (doMakePSF) {
    ImagingTable::Groups facet_groups = groupTable.FacetGroups([&](const ImagingTableEntry& entry) {
      const bool is_first_polarization = entry.polarization == *_settings.polarizations.begin();
      return (entry.isDdPsf == doMakeDdPsf) && is_first_polarization;
    });
    if (_settings.reuse_psf) {
      std::vector<ImagingTableEntry*> entries;
      for (const ImagingTable::Group& facet_group : facet_groups) {
        entries.push_back(facet_group.front().get());
      }
      loadExistingImages(LoadExistingImagesJob::Kind::kPsf, std::move(entries));
    } else {
      StartJobSchedulerForFacetGroups(facet_groups, _settings, job_scheduler_.get(),
                                      GriddingJob::Invert);
      for (ImagingTable::Group& facet_group : facet_groups) {
        ImagePsf(std::move(facet_group));
      }
      is_first_inversion_job_ = false;
      job_scheduler_->Finish();

      if (!doMakeDdPsf) stitchFacets(groupTable, *psf_images_, StitchImageType::kPSF);
    }
  }

  if (!_settings.make_psf_only) {
    runFirstInversions(groupTable, primaryBeam);
  }

  if (!_settings.make_psf_only) {
    runMajorIterations(groupTable, primaryBeam);
  }
}

void WSClean::initializeModelImages(size_t facet_group_size, const ImagingTableEntry& entry,
                                    Polarization polarization, size_t maxFacetGroupIndex) {
  _modelImages.SetWSCFitsWriter(createWSCFitsWriter(entry, polarization, false, true));

  if (_settings.continued_run) {
    readExistingModelImages(facet_group_size, entry, polarization, maxFacetGroupIndex);
  } else {
    // Set model to zero: already done if this is YX of XY/YX imaging combi
    if (!(polarization == Polarization::YX &&
          _settings.polarizations.count(Polarization::XY) != 0)) {
      Image modelImage(_settings.trimmed_image_width, _settings.trimmed_image_height, 0.0f);
      _modelImages.Store(modelImage, polarization, entry.outputChannelIndex, false);
      if (IsLinearAndComplex(polarization))
        _modelImages.Store(modelImage, polarization, entry.outputChannelIndex, true);
    }
  }
}

void WSClean::readExistingModelImages(size_t num_facets, const ImagingTableEntry& entry,
                                      Polarization polarization, size_t maxFacetGroupIndex) {
  // load image(s) from disk and store them in the model-image cache.
  for (size_t i = 0; i != entry.imageCount; ++i) {
    std::string prefix = ImageFilename::GetPrefix(_settings, polarization, entry.outputChannelIndex,
                                                  entry.outputIntervalIndex, i == 1);

    aocommon::FitsReader reader(prefix + PredictModelFileSuffix());
    Logger::Info << "Reading " << reader.Filename() << "...\n";

    const bool resetGridder = overrideImageSettings(reader);

    // TODO check phase centre

    // FIXME: resetGridder in conjuncion with overrideImageSettings makes sure
    // that the image dimensions are set and passed to the job scheduler
    // only once. This probably can be simplified?
    if (resetGridder) {
      // Do not reset model column for a continued_run
      if (!_settings.continued_run) {
        wsclean::ResetModelColumns(*_msHelper, entry);
      }
      job_scheduler_->Finish();
      // Recreating the job scheduler destroys its image caches. This only
      // happens in predict mode, where these caches are not used.
      assert(!psf_images_ && !residual_images_);
      job_scheduler_ = MakeJobScheduler();
      StartJobSchedulerForFacetGroup(_settings, job_scheduler_.get(), GriddingJob::Predict,
                                     num_facets, getMaxNrMSProviders() * (maxFacetGroupIndex + 1));
    }

    if (!_imageWeightCache) {
      // The construction of the weight cache is delayed in prediction mode,
      // because only now the image size and scale is known.
      // With MF weighting, RunPredict() made the weight cache already.
      _imageWeightCache = createWeightCache();
    }

    WSCFitsWriter writer(reader);
    _modelImages.SetWSCFitsWriter(writer);

    Image buffer(_settings.trimmed_image_width, _settings.trimmed_image_height);
    const Polarization counterpart =
        polarization == Polarization::StokesQ ? Polarization::StokesU : Polarization::StokesQ;
    math::ReadImageInFixedFrame(
        _settings, reader, polarization,
        ImageFilename::GetPrefix(_settings, counterpart, entry.outputChannelIndex,
                                 entry.outputIntervalIndex, false) +
            PredictModelFileSuffix(),
        buffer);
    for (size_t j = 0; j != _settings.trimmed_image_width * _settings.trimmed_image_height; ++j) {
      if (!std::isfinite(buffer[j]))
        throw std::runtime_error(
            "The input image contains non-finite values -- can't predict "
            "from an image with non-finite values");
    }
    _modelImages.Store(buffer, polarization, entry.outputChannelIndex, i == 1);
  }
}

void WSClean::InitializePredictImageSettings() {
  const std::string prefix =
      ImageFilename::GetPrefix(_settings, *_settings.polarizations.begin(), 0, 0, false);
  aocommon::FitsReader reader(prefix + PredictModelFileSuffix());
  overrideImageSettings(reader);
}

bool WSClean::overrideImageSettings(const aocommon::FitsReader& reader) {
  bool resetGridder = false;
  if (_settings.trimmed_image_width == 0 && _settings.trimmed_image_height == 0) {
    _settings.trimmed_image_width = reader.ImageWidth();
    _settings.trimmed_image_height = reader.ImageHeight();
    _settings.RecalculateDerivedDimensions();
    resetGridder = true;
  } else if (reader.ImageWidth() != _settings.trimmed_image_width ||
             reader.ImageHeight() != _settings.trimmed_image_height) {
    std::ostringstream msg;
    msg << "Inconsistent image size: dimensions of input image did not "
           "match, input: "
        << reader.ImageWidth() << " x " << reader.ImageHeight()
        << ", specified: " << _settings.trimmed_image_width << " x "
        << _settings.trimmed_image_height;
    throw std::runtime_error(msg.str());
  }

  if (reader.PixelSizeX() == 0.0 || reader.PixelSizeY() == 0.0)
    Logger::Warn << "Warning: input fits file misses the pixel size keywords.\n";
  else if (_settings.pixel_scale_x == 0 && _settings.pixel_scale_y == 0) {
    _settings.pixel_scale_x = reader.PixelSizeX();
    _settings.pixel_scale_y = reader.PixelSizeY();
    Logger::Debug << "Using pixel size of " << Angle::ToNiceString(_settings.pixel_scale_x) << " x "
                  << Angle::ToNiceString(_settings.pixel_scale_y) << ".\n";
    resetGridder = true;
  }
  // Check if image corresponds with image dimensions of the settings
  // Here I require the pixel scale to be accurate enough so that the image
  // is at most 1/10th pixel larger/smaller.
  else if (std::fabs(reader.PixelSizeX() - _settings.pixel_scale_x) *
                   _settings.trimmed_image_width >
               0.1 * _settings.pixel_scale_x ||
           std::fabs(reader.PixelSizeY() - _settings.pixel_scale_y) *
                   _settings.trimmed_image_height >
               0.1 * _settings.pixel_scale_y) {
    std::ostringstream msg;
    msg << "Inconsistent pixel size: pixel size of input image did not "
           "match. Input: "
        << reader.PixelSizeX() << " x " << reader.PixelSizeY()
        << ", specified: " << _settings.pixel_scale_x << " x " << _settings.pixel_scale_y;
    throw std::runtime_error(msg.str());
  }
  if (_settings.pixel_scale_x == 0.0 || _settings.pixel_scale_y == 0.0) {
    throw std::runtime_error(
        "Could not determine proper pixel size. The input image did not "
        "provide proper pixel size values, and no or an invalid -scale was "
        "provided to WSClean");
  }
  return resetGridder;
}

void WSClean::predictGroup(const ImagingTable& group_table) {
  const bool gridPolarizationsAtOnce =
      _settings.gridder_type == GridderType::IDG && _settings.polarizations.size() != 1;

  if (_facetCount != 0) {
    ResetModelColumns(group_table.FacetGroups());
  }

  const aocommon::Polarization first_polarization = *_settings.polarizations.begin();

  // Gather all facet groups on which we will operate in the next loop (filter for polarization).
  // This is required so that the job scheduler can compute resource allocation when we start it.
  // NB! This is (hopefully) a temporary requirement that will go away with further development.
  ImagingTable::Groups all_filtered_facet_groups;
  for (size_t group_index = 0; group_index != group_table.IndependentGroupCount(); ++group_index) {
    const ImagingTable independent_group = group_table.GetIndependentGroup(group_index);
    ImagingTable::Groups facet_groups = independent_group.FacetGroups();
    ImagingTable::Groups filtered_facet_groups =
        !gridPolarizationsAtOnce ? facet_groups
                                 : FilterGroupsForPolarization(facet_groups, first_polarization);
    all_filtered_facet_groups.insert(all_filtered_facet_groups.end(), filtered_facet_groups.begin(),
                                     filtered_facet_groups.end());
  }

  // Now that we have an object with all the groups the job scheduler can be started.
  StartJobSchedulerForFacetGroups(all_filtered_facet_groups, _settings, job_scheduler_.get(),
                                  GriddingJob::Predict,
                                  getMaxNrMSProviders() * (group_table.MaxFacetGroupIndex() + 1));

  // The independent groups are output channels.
  for (size_t group_index = 0; group_index != group_table.IndependentGroupCount(); ++group_index) {
    const ImagingTable independent_group = group_table.GetIndependentGroup(group_index);
    ImagingTable::Groups facet_groups = independent_group.FacetGroups();

    // Initialize the model images before entering the gridding loop. This is
    // necessary because in IDG mode, predicting Stokes I will require all
    // model images to have been initialized.
    // TODO: also read and partition the model images in a job; this needs a way to
    // re-create the job scheduler, and would lose the overlap with the prediction.
    for (ImagingTable::Group& facet_group : facet_groups) {
      // For facet-based prediction: facet_group contains only a list of facets
      // from the same (full) image. The facet_group data for the full model image can
      // be inferred from the first entry in the facet_group table
      _modelImages.Initialize(createWSCFitsWriter(*facet_group.front(), false, true),
                              _settings.polarizations.size(), _settings.channels_out, _facetCount,
                              _settings.prefix_name + "-model");

      readExistingModelImages(facet_group.size(), *facet_group.front(),
                              facet_group.front()->polarization, group_table.MaxFacetGroupIndex());
      if (_facetCount != 0) {
        // Partitioned directly instead of in a job, so that it overlaps with the
        // prediction of the previous facet groups.
        PartitionModelIntoFacets(_settings, {facet_group}, _modelImages, nullptr);
      }
    }

    ImagingTable::Groups filtered_facet_groups =
        !gridPolarizationsAtOnce ? facet_groups
                                 : FilterGroupsForPolarization(facet_groups, first_polarization);
    // facet groups of different polarizations
    for (ImagingTable::Group& facet_group : filtered_facet_groups) {
      Predict(facet_group);
    }
  }
  job_scheduler_->Finish();
}

void WSClean::runFirstInversions(ImagingTable& groupTable,
                                 std::unique_ptr<PrimaryBeam>& primaryBeam) {
  std::vector<ImagingTable::Groups> facetGroupsQueue;
  if (_settings.request_polarizations_at_once) {
    facetGroupsQueue.emplace_back(groupTable.FacetGroups([&](const ImagingTableEntry& entry) {
      return !entry.isDdPsf && (entry.polarization == *_settings.polarizations.begin());
    }));
  } else if (_settings.parallelize_polarizations) {
    facetGroupsQueue.emplace_back(groupTable.FacetGroups());
  } else {
    // Only use parallelism for entries with the same polarization.
    for (aocommon::Polarization polarization : _settings.polarizations) {
      facetGroupsQueue.emplace_back(groupTable.FacetGroups([&](const ImagingTableEntry& entry) {
        return !entry.isDdPsf && (entry.polarization == polarization);
      }));
    }
  }
  for (ImagingTable::Groups& facet_groups : facetGroupsQueue) {
    // TODO: Run the primary beam jobs in parallel with the gridding jobs below.
    // Before it was a job, the beam was made while the gridding ran. Now that
    // top-level jobs run one at a time, making the beam adds to the run time.
    if (PrimaryBeamJob::IsNeeded(_settings)) {
      std::vector<PrimaryBeamJob> jobs =
          PrimaryBeamJob::Make(_settings, facet_groups, *_msHelper, *_imageWeightCache,
                               _observationInfo, _l_shift, _m_shift);
      if (!jobs.empty()) {
        StartTopLevelJobs();
        for (PrimaryBeamJob& job : jobs) {
          job_scheduler_->Run(std::move(job), [](PrimaryBeamJob::Result&) {});
        }
        job_scheduler_->Finish();
        // The images are corrected with the beam images on disk, which every
        // node can read, so this primary beam doesn't need the measurement sets.
        primaryBeam = std::make_unique<PrimaryBeam>(_settings);
        primaryBeam->SetPhaseCentre(_observationInfo.phaseCentreRA, _observationInfo.phaseCentreDec,
                                    _l_shift, _m_shift);
      }
    }

    if (_settings.reuse_dirty) {
      const Polarization first_polarization = *_settings.polarizations.begin();
      // maxFacetGroupIndex is always 1
      const size_t max_facet_group_index = 1;
      std::vector<ImagingTableEntry*> entries;
      for (const ImagingTable::Group& facet_group : facet_groups) {
        for (const std::shared_ptr<ImagingTableEntry>& entry : facet_group) {
          initializeModelImages(facet_group.size(), *entry, first_polarization,
                                max_facet_group_index);
          entries.push_back(entry.get());
        }
      }
      loadExistingImages(LoadExistingImagesJob::Kind::kDirty, std::move(entries));
    } else {
      StartJobSchedulerForFacetGroups(facet_groups, _settings, job_scheduler_.get(),
                                      GriddingJob::Invert);
      for (ImagingTable::Group& facet_group : facet_groups) {
        runFirstInversionGroup(facet_group);
      }
      job_scheduler_->Finish();
    }
  }

  if (_settings.request_polarizations_at_once) {
    groupTable.AssignGridDataFromPolarization(*_settings.polarizations.begin());
  }
  if (!_settings.reuse_dirty) stitchFacets(groupTable, *residual_images_, StitchImageType::kDirty);
}

void WSClean::runFirstInversionGroup(ImagingTable::Group& facet_group) {
  const bool doMakePSF =
      _settings.deconvolution_iteration_count > 0 || _settings.make_psf || _settings.make_psf_only;

  ImageMain(facet_group, true, !doMakePSF);
  // When facets are used, the model images are initialized inside stitchFacets()
  if (_facetCount == 0) {
    // With IDG, all polarizations are gridded at once and the group only
    // holds the first one, so the model images of all polarizations have to
    // be initialized.
    const bool is_full_stokes =
        _settings.gridder_type == GridderType::IDG && _settings.polarizations.size() != 1;
    // maxFacetGroupIndex is always 1
    const size_t maxFacetGroupIndex = 1;
    for (const std::shared_ptr<ImagingTableEntry>& entry : facet_group) {
      if (is_full_stokes) {
        for (Polarization polarization : _settings.polarizations) {
          initializeModelImages(facet_group.size(), *entry, polarization, maxFacetGroupIndex);
        }
      } else {
        initializeModelImages(facet_group.size(), *entry, entry->polarization, maxFacetGroupIndex);
      }
    }
  }
}

void WSClean::runMajorIterations(ImagingTable& groupTable,
                                 std::unique_ptr<PrimaryBeam>& primaryBeam) {
  std::unique_ptr<radler::WorkTable> deconvolution_table = groupTable.CreateDeconvolutionTable(
      _settings.deconvolution_channel_count, *psf_images_, _modelImages, *residual_images_);

  ImagingTable tableWithoutDdPsf(groupTable,
                                 [](const ImagingTableEntry& entry) { return !entry.isDdPsf; });

  ImagingTable::Groups facet_groups =
      tableWithoutDdPsf.FacetGroups([](const ImagingTableEntry& entry) { return true; });

  _deconvolution.emplace(_settings.GetRadlerSettings(), std::move(deconvolution_table),
                         minTheoreticalBeamSize(tableWithoutDdPsf));

  if (_settings.deconvolution_iteration_count > 0) {
    // Start major cleaning loop
    _majorIterationNr = 1;
    bool reachedMajorThreshold = false;
    do {
      const size_t cycle_period =
          job_metrics_.BeginPeriod("major cycle " + std::to_string(_majorIterationNr));
      reachedMajorThreshold = RunJobAndWait(DeconvolutionJob(*_deconvolution, _majorIterationNr))
                                  ->another_iteration_required;
#ifdef __GLIBC__
      // The deconvolution threads free many large buffers inside glibc's
      // per-thread arenas. While the memory is available for WSClean, glibc
      // only returns free memory at the top of an arena to the OS, so without
      // this most of it stays mapped after deconvolution.
      malloc_trim(0);
#endif

      if (_settings.are_iteration_residuals_saved && reachedMajorThreshold) {
        // The facets of a facet group share one image, so use the first facet in the group to
        // write.
        std::vector<const ImagingTableEntry*> entries;
        for (const ImagingTable::Group& group : facet_groups)
          entries.push_back(group.front().get());
        RunJobAndWait(WriteImagesJob(WriteImagesJob::Kind::kIterationResidual, std::move(entries),
                                     *residual_images_, _majorIterationNr, FitsWriterFactory()));
      }

      const bool is_finished = !reachedMajorThreshold;
      if (is_finished) {
        std::vector<const ImagingTableEntry*> entries;
        for (const ImagingTable::Group& group : facet_groups)
          entries.push_back(group.front().get());
        RunJobAndWait(WriteImagesJob(WriteImagesJob::Kind::kModel, std::move(entries), _modelImages,
                                     _majorIterationNr, FitsWriterFactory()));
      }

      const bool skip_iteration = is_finished && _settings.skip_final_iteration;
      // The model facets may still be necessary for writing facet-pb corrected
      // images; so even if skip_iteration == true, do the partitioning if facet
      // corrections are used.
      if (_facetCount != 0 && (!skip_iteration || _settings.UseFacetCorrections())) {
        RunJobAndWait(FacetPartitionJob(facet_groups, _modelImages, _infoPerChannel));
      }
      if (_settings.deconvolution_m_gain != 1.0 && !skip_iteration) {
        if (_facetCount != 0) ResetModelColumns(facet_groups);

        if (_settings.request_polarizations_at_once) {
          const aocommon::Polarization first_polarization = *_settings.polarizations.begin();
          ImagingTable::Groups first_polarization_facet_groups =
              FilterGroupsForPolarization(facet_groups, first_polarization);
          StartJobSchedulerForFacetGroups(
              first_polarization_facet_groups, _settings, job_scheduler_.get(),
              GriddingJob::Predict,
              getMaxNrMSProviders() * (tableWithoutDdPsf.MaxFacetGroupIndex() + 1));
          for (ImagingTable::Group& facet_group : first_polarization_facet_groups) {
            Predict(facet_group);
          }
          job_scheduler_->Finish();

          StartJobSchedulerForFacetGroups(first_polarization_facet_groups, _settings,
                                          job_scheduler_.get(), GriddingJob::Invert);
          for (ImagingTable::Group& facet_group : first_polarization_facet_groups) {
            ImageMain(facet_group, false, false);
          }
          job_scheduler_->Finish();
        } else if (_settings.parallelize_polarizations) {
          StartJobSchedulerForFacetGroups(
              facet_groups, _settings, job_scheduler_.get(), GriddingJob::Predict,
              getMaxNrMSProviders() * (tableWithoutDdPsf.MaxFacetGroupIndex() + 1));
          for (const ImagingTable::Group& facet_group : facet_groups) {
            Predict(facet_group);
          }
          job_scheduler_->Finish();

          StartJobSchedulerForFacetGroups(facet_groups, _settings, job_scheduler_.get(),
                                          GriddingJob::Invert);
          for (ImagingTable::Group& facet_group : facet_groups) {
            ImageMain(facet_group, false, false);
          }
          job_scheduler_->Finish();
        } else {  // only parallelize channels
          for (aocommon::Polarization polarization : _settings.polarizations) {
            ImagingTable::Groups polarization_facet_groups =
                FilterGroupsForPolarization(facet_groups, polarization);
            StartJobSchedulerForFacetGroups(
                polarization_facet_groups, _settings, job_scheduler_.get(), GriddingJob::Predict,
                getMaxNrMSProviders() * (tableWithoutDdPsf.MaxFacetGroupIndex() + 1));
            for (const ImagingTable::Group& facet_group : polarization_facet_groups) {
              Predict(facet_group);
            }
            job_scheduler_->Finish();
          }

          for (aocommon::Polarization polarization : _settings.polarizations) {
            ImagingTable::Groups polarization_facet_groups =
                FilterGroupsForPolarization(facet_groups, polarization);
            StartJobSchedulerForFacetGroups(polarization_facet_groups, _settings,
                                            job_scheduler_.get(), GriddingJob::Invert);
            for (ImagingTable::Group& facetGroup : polarization_facet_groups) {
              ImageMain(facetGroup, false, false);
            }
            job_scheduler_->Finish();
          }
        }
        stitchFacets(tableWithoutDdPsf, *residual_images_, StitchImageType::kOther);
      }

      job_metrics_.LogStatistics(cycle_period);
      ++_majorIterationNr;
    } while (reachedMajorThreshold);

    --_majorIterationNr;
    Logger::Info << _majorIterationNr << " major iterations were performed.\n";
  }

  if (_settings.apply_facet_beam && _settings.deconvolution_iteration_count != 0) {
    // The model facet images have already been corrected for their average gain
    // correction, so the full image can just be re-stitch from the facet images
    // to make the "fpb" facet corrected model images.
    stitchFacets(tableWithoutDdPsf, _modelImages, StitchImageType::kFacetPbModel);
  }

  RunJobAndWait(RestoreImagesJob(facet_groups, *residual_images_, _modelImages, _infoPerChannel,
                                 primaryBeam.get(), FitsWriterFactory()));

  if (_settings.save_source_list) {
    RunJobAndWait(SourceListJob(tableWithoutDdPsf, _imagingTable, *psf_images_, _modelImages,
                                *residual_images_, *_deconvolution, _infoPerChannel,
                                _observationInfo, _l_shift, _m_shift));
  }

  _deconvolution->FreeDeconvolutionAlgorithms();
}

MSSelection WSClean::selectInterval(MSSelection& fullSelection, size_t intervalIndex) {
  if (_settings.intervals_out == 1)
    return fullSelection;
  else {
    size_t start_index;
    size_t end_index;
    if (fullSelection.HasInterval()) {
      start_index = fullSelection.IntervalStart();
      end_index = fullSelection.IntervalEnd();
    } else {
      Logger::Info << "Counting number of scans... ";
      Logger::Info.Flush();
      start_index = 0;
      if (in_memory_data_.empty()) {
        casacore::MeasurementSet ms(_settings.filenames[0]);
        casacore::ScalarColumn<double> timeColumn(
            ms, casacore::MS::columnName(casacore::MSMainEnums::TIME));
        double time = timeColumn(0);
        end_index = 1;
        for (size_t row = 0; row != ms.nrow(); ++row) {
          if (time != timeColumn(row)) {
            ++end_index;
            time = timeColumn(row);
          }
        }
      } else {
        double time = in_memory_data_[0]->rows[0].time;
        end_index = 1;
        for (const InMemoryRow& row : in_memory_data_[0]->rows) {
          if (time != row.time) {
            ++end_index;
            time = row.time;
          }
        }
      }
      Logger::Info << "DONE (" << end_index << ")\n";
      // Store the full interval in the selection, so that it doesn't need to
      // be determined again.
      fullSelection.SetInterval(start_index, end_index);
    }
    if (_settings.intervals_out > end_index - start_index) {
      std::ostringstream str;
      str << "Invalid interval selection: " << _settings.intervals_out
          << " intervals requested, but measurement set has only " << end_index - start_index
          << " intervals.";
      throw std::runtime_error(str.str());
    }
    MSSelection newSelection(fullSelection);
    newSelection.SetInterval(
        start_index + (end_index - start_index) * intervalIndex / _settings.intervals_out,
        start_index + (end_index - start_index) * (intervalIndex + 1) / _settings.intervals_out);
    return newSelection;
  }
}

void WSClean::makeImagingTable(size_t outputIntervalIndex) {
  std::set<aocommon::ChannelInfo> channelSet;
  const bool use_in_memory_data = !in_memory_data_.empty();
  const size_t ms_count = use_in_memory_data ? in_memory_data_.size() : _settings.filenames.size();
  _msBands.assign(ms_count, aocommon::MultiBandData());
  for (size_t i = 0; i != ms_count; ++i) {
    std::set<size_t> dataDescIds;

    if (use_in_memory_data) {
      _msBands[i] = in_memory_data_[i]->bands;
      dataDescIds =
          std::set<size_t>(_msBands[i].DataDescIds().begin(), _msBands[i].DataDescIds().end());
    } else {
      casacore::MeasurementSet ms(_settings.filenames[i]);
      _msBands[i] = aocommon::MultiBandData(ms);
      dataDescIds = _msBands[i].GetUsedDataDescIds(ms);
      if (dataDescIds.size() != _msBands[i].BandCount()) {
        Logger::Debug << dataDescIds.size() << "/" << _msBands[i].BandCount()
                      << " spws are used of " << _settings.filenames[i] << '\n';
      }
    }

    // Apply user selection: remove unselected spws
    if (!_settings.spectral_windows.empty()) {
      for (std::set<size_t>::iterator d = dataDescIds.begin(); d != dataDescIds.end();) {
        if (_settings.spectral_windows.find(_msBands[i].GetBandIndex(*d)) ==
            _settings.spectral_windows.end())
          d = dataDescIds.erase(d);
        else
          ++d;
      }
    }
    // accumulate channel info
    for (const size_t dataDescId : dataDescIds) {
      bool increasing = true;
      if (_msBands[i][dataDescId].ChannelCount() >= 2) {
        increasing = _msBands[i][dataDescId].Channel(1) > _msBands[i][dataDescId].Channel(0);
      }
      channelSet.insert(_msBands[i][dataDescId].Channel(0));
      for (size_t ch = 1; ch != _msBands[i][dataDescId].ChannelCount(); ++ch) {
        bool chanIncreasing =
            _msBands[i][dataDescId].Channel(ch) > _msBands[i][dataDescId].Channel(ch - 1);
        if (chanIncreasing != increasing)
          throw std::runtime_error(
              "Your measurement set has an incorrect frequency axis: the "
              "channels do neither only increase nor only decrease in "
              "frequency");
        if (_msBands[i][dataDescId].Channel(ch) == _msBands[i][dataDescId].Channel(ch - 1))
          throw std::runtime_error(
              "Your measurement set has an incorrect frequency axis: two "
              "adjacent channels had the same frequency. Channels should "
              "either strictly increase or strictly decrease in frequency.");
        channelSet.insert(_msBands[i][dataDescId].Channel(ch));
      }
    }
  }
  if (channelSet.size() < _settings.channels_out) {
    std::ostringstream str;
    str << "Parameter '-channels-out' was set to an invalid value: " << _settings.channels_out
        << " output channels requested, but combined in all specified "
           "measurement sets, there are only "
        << channelSet.size() << " unique channels.";
    throw std::runtime_error(str.str());
  }
  const std::vector<aocommon::ChannelInfo> inputChannelFrequencies(channelSet.begin(),
                                                                   channelSet.end());
  Logger::Debug << "Total nr of channels found in measurement sets: "
                << inputChannelFrequencies.size() << '\n';

  _imagingTable.Clear();

  ImagingTableEntry templateEntry;
  templateEntry.joinedGroupIndex = 0;
  templateEntry.squaredDeconvolutionIndex = 0;

  // for(size_t interval=0; interval!=_settings.intervals_out; ++interval)
  //{
  for (size_t outChannelIndex = 0; outChannelIndex != _settings.channels_out; ++outChannelIndex) {
    makeImagingTableEntry(inputChannelFrequencies, outputIntervalIndex, outChannelIndex,
                          templateEntry);
    templateEntry.outputChannelIndex = outChannelIndex;

    if (_settings.joined_frequency_deconvolution) {
      templateEntry.joinedGroupIndex = 0;
    }
    addPolarizationsToImagingTable(templateEntry);
  }
  //}
  _imagingTable.Update();
  _imagingTable.Print();
}

void WSClean::makeImagingTableEntry(const std::vector<aocommon::ChannelInfo>& channels,
                                    size_t outIntervalIndex, size_t outChannelIndex,
                                    ImagingTableEntry& entry) {
  size_t startCh, endCh;
  if (_settings.end_channel != 0) {
    if (_settings.end_channel > channels.size())
      throw std::runtime_error("Bad channel selection -- more channels selected than available");
    startCh = _settings.start_channel;
    endCh = _settings.end_channel;
  } else {
    startCh = 0;
    endCh = channels.size();
  }
  std::vector<aocommon::ChannelInfo> groupChannels(channels.begin() + startCh,
                                                   channels.begin() + endCh);

  if (_settings.divide_channel_frequencies.empty()) {
    makeImagingTableEntryChannelSettings(groupChannels, outIntervalIndex, outChannelIndex,
                                         _settings.channels_out, entry);
  } else {
    // We need to separately divide the channels into groups as specified and
    // call the freq division for the group corresponding with the
    // outChannelIndex.
    const size_t nSplits = _settings.divide_channel_frequencies.size();
    for (size_t i = 0; i != nSplits + 1; ++i) {
      const size_t outChannelStart = _settings.channels_out * i / (nSplits + 1);
      const size_t outChannelEnd = _settings.channels_out * (i + 1) / (nSplits + 1);
      if (outChannelIndex >= outChannelStart && outChannelIndex < outChannelEnd) {
        double splitFreqLow = (i == 0) ? 0.0 : _settings.divide_channel_frequencies[i - 1];
        double splitFreqHigh = (i == nSplits) ? std::numeric_limits<double>::max()
                                              : _settings.divide_channel_frequencies[i];
        std::vector<aocommon::ChannelInfo> splittedChannels;
        for (const aocommon::ChannelInfo& channel : groupChannels) {
          if (channel.Frequency() >= splitFreqLow && channel.Frequency() < splitFreqHigh)
            splittedChannels.emplace_back(channel);
        }
        size_t nOutChannels = outChannelEnd - outChannelStart;
        makeImagingTableEntryChannelSettings(splittedChannels, outIntervalIndex,
                                             outChannelIndex - outChannelStart, nOutChannels,
                                             entry);
      }
    }
  }

  if (_settings.spectral_correction.empty())
    entry.siCorrection = 1.0;
  else {
    double bandwidthCentre = 0.5 * (channels.front().Frequency() + channels.back().Frequency());
    double chCentralFrequency = 0.5 * (entry.lowestFrequency + entry.highestFrequency);
    double chFlux = schaapcommon::fitters::NonLinearPowerLawFitter::Evaluate(
        chCentralFrequency, _settings.spectral_correction, _settings.spectral_correction_frequency);
    double midFlux = schaapcommon::fitters::NonLinearPowerLawFitter::Evaluate(
        bandwidthCentre, _settings.spectral_correction, _settings.spectral_correction_frequency);
    entry.siCorrection = midFlux / chFlux;
    if (outChannelIndex == 0)
      Logger::Debug << "SI correction for first channel: " << entry.siCorrection << '\n';
    if (outChannelIndex + 1 == _settings.channels_out)
      Logger::Debug << "SI correction for last channel: " << entry.siCorrection << '\n';
  }

  entry.part_index_per_ms.resize(in_memory_data_.empty() ? _settings.filenames.size()
                                                         : in_memory_data_.size());
}

void WSClean::makeImagingTableEntryChannelSettings(
    const std::vector<aocommon::ChannelInfo>& channels, size_t outIntervalIndex,
    size_t outChannelIndex, size_t nOutChannels, ImagingTableEntry& entry) {
  size_t chLowIndex, chHighIndex;
  if (_settings.divide_channels_by_gaps) {
    std::multimap<double, size_t> gaps;
    for (size_t i = 1; i != channels.size(); ++i) {
      double left = channels[i - 1].Frequency();
      double right = channels[i].Frequency();
      gaps.emplace(right - left, i);
    }
    std::vector<size_t> orderedGaps;
    auto iter = gaps.rbegin();
    for (size_t i = 0; i != nOutChannels - 1; ++i) {
      if (iter == gaps.rend())
        throw std::runtime_error("Channel gap division leads to invalid selection");
      orderedGaps.push_back(iter->second);
      ++iter;
    }
    std::sort(orderedGaps.begin(), orderedGaps.end());
    if (outChannelIndex == 0)
      chLowIndex = 0;
    else
      chLowIndex = orderedGaps[outChannelIndex - 1];
    if (outChannelIndex + 1 == nOutChannels)
      chHighIndex = channels.size() - 1;
    else
      chHighIndex = orderedGaps[outChannelIndex] - 1;
  } else {
    chLowIndex = outChannelIndex * channels.size() / nOutChannels;
    chHighIndex = (outChannelIndex + 1) * channels.size() / nOutChannels - 1;
    if (chLowIndex == chHighIndex + 1)
      throw std::runtime_error("Too many output channels requested: output channel " +
                               std::to_string(outChannelIndex) +
                               " would be empty. Number of output channels requested: " +
                               std::to_string(_settings.channels_out) +
                               ". Number of channels in the measurement set(s) available (after "
                               "applying channel range selections and splits): " +
                               std::to_string(channels.size()));
  }
  if (channels[chLowIndex].Frequency() > channels[chHighIndex].Frequency())
    std::swap(chLowIndex, chHighIndex);
  entry.inputChannelCount = chHighIndex + 1 - chLowIndex;
  entry.lowestFrequency = channels[chLowIndex].Frequency();
  entry.highestFrequency = channels[chHighIndex].Frequency();
  entry.bandStartFrequency = entry.lowestFrequency - channels[chLowIndex].Width() * 0.5;
  entry.bandEndFrequency = entry.highestFrequency + channels[chHighIndex].Width() * 0.5;
  entry.outputIntervalIndex = outIntervalIndex;
}

void WSClean::addPolarizationsToImagingTable(ImagingTableEntry& templateEntry) {
  for (Polarization p : _settings.polarizations) {
    const bool isFirstPol = (p == *_settings.polarizations.begin());
    templateEntry.polarization = p;
    if (p == Polarization::XY)
      templateEntry.imageCount = 2;
    else if (p == Polarization::YX)
      templateEntry.imageCount = 0;
    else
      templateEntry.imageCount = 1;

    if (_ddPsfCount && isFirstPol) {
      ImagingTableEntry ddPsfTemplateEntry(templateEntry);
      ddPsfTemplateEntry.isDdPsf = true;
      addFacetsToImagingTable(ddPsfTemplateEntry, _ddPsfCount);
    }
    addFacetsToImagingTable(templateEntry, _facetCount);

    if (!_settings.joined_polarization_deconvolution) {
      ++templateEntry.joinedGroupIndex;
      ++templateEntry.squaredDeconvolutionIndex;
    }
  }

  if (_settings.joined_polarization_deconvolution) {
    ++templateEntry.joinedGroupIndex;
    ++templateEntry.squaredDeconvolutionIndex;
  }
}

void WSClean::addFacetsToImagingTable(ImagingTableEntry& templateEntry, const size_t facet_count) {
  // Create a single entry (with facetIndex == 0) when facets are not used.
  const size_t facet_entry_count = std::max(facet_count, std::size_t(1));
  for (size_t f = 0; f != facet_entry_count; ++f) {
    auto entry = std::make_unique<ImagingTableEntry>(templateEntry);
    entry->facetIndex = f;
    entry->facet.reset();  // updateFacetsInImagingTable will set the facet.
    _imagingTable.AddEntry(std::move(entry));
  }
  ++templateEntry.facetGroupIndex;
}

void WSClean::applyFacetSelection(
    const std::vector<std::shared_ptr<schaapcommon::facets::Facet>>& facets) {
  assert(!_settings.selected_facets.empty());

  std::map<std::string, size_t> facet_name_and_index;
  for (size_t i = 0; i != facets.size(); ++i) {
    const std::string facet_name = boost::to_lower_copy(facets[i]->DirectionLabel());
    facet_name_and_index.emplace(facet_name, i);
  }

  std::set<size_t> selected_facet_indices;
  for (const std::string& selected_facet : _settings.selected_facets) {
    const std::string facet_label = boost::to_lower_copy(selected_facet);
    const std::map<std::string, size_t>::const_iterator iter =
        facet_name_and_index.find(facet_label);
    if (iter == facet_name_and_index.end())
      throw std::runtime_error("Could not find one of the selected facets: '" + selected_facet +
                               "' is not in the facet region file");
    selected_facet_indices.insert(iter->second);
    aocommon::Logger::Debug << "Selected facet '" << selected_facet << "' (" << iter->second
                            << ")\n";
  }

  auto is_selected = [&selected_facet_indices](const ImagingTableEntry& entry) -> bool {
    return selected_facet_indices.contains(entry.facetIndex);
  };
  _imagingTable = ImagingTable(_imagingTable, is_selected);
}

void WSClean::updateFacetsInImagingTable(
    const std::vector<std::shared_ptr<schaapcommon::facets::Facet>>& facets, bool updateDdPsfs) {
  for (ImagingTableEntry& entry : _imagingTable) {
    if (entry.isDdPsf != updateDdPsfs) continue;
    assert(entry.facetIndex < facets.size());
    entry.facet = facets[entry.facetIndex];
    // Calculate phase center delta for entry
    entry.centreShiftX =
        entry.facet->GetUntrimmedBoundingBox().Centre().x - _settings.trimmed_image_width / 2;
    entry.centreShiftY =
        entry.facet->GetUntrimmedBoundingBox().Centre().y - _settings.trimmed_image_height / 2;
  }
}

WSCFitsWriterFactory WSClean::FitsWriterFactory() const {
  return WSCFitsWriterFactory(_settings, _deconvolution, _observationInfo, _l_shift, _m_shift,
                              _majorIterationNr, _infoPerChannel, _lastStartTime);
}

WSCFitsWriter WSClean::createWSCFitsWriter(const ImagingTableEntry& entry,
                                           const OutputChannelInfo& channel_info, bool isImaginary,
                                           bool isModel) const {
  return FitsWriterFactory().Create(entry, entry.polarization, channel_info, isImaginary, isModel);
}

WSCFitsWriter WSClean::createWSCFitsWriter(const ImagingTableEntry& entry, bool isImaginary,
                                           bool isModel) const {
  return FitsWriterFactory().Create(entry, isImaginary, isModel);
}

WSCFitsWriter WSClean::createWSCFitsWriter(const ImagingTableEntry& entry,
                                           Polarization polarization, bool isImaginary,
                                           bool isModel) const {
  return FitsWriterFactory().Create(entry, polarization, isImaginary, isModel);
}

}  // namespace wsclean
