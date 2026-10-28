#include "wsclean.h"

#include "../math/imageoperations.h"

#include "../io/componentlistwriter.h"
#include "../io/facetreader.h"
#include "../io/imagecaches.h"
#include "../io/imagefilename.h"
#include "../io/imageweightcache.h"
#include "../io/psfprocessing.h"
#include "../io/wscfitswriter.h"

#include "../scheduling/jobscheduler.h"

#include "../system/application.h"

#include "../structures/facetutil.h"
#include "../structures/imageweights.h"
#include "../structures/msselection.h"
#include "../structures/primarybeam.h"

#include <radler/radler.h>

#include "../idg/averagebeam.h"
#include "../idg/idgmsgridder.h"

#include "../math/renderer.h"
#include "../math/tophatconvolution.h"
#include "../math/subpixelrenderer.h"

#include "../model/model.h"

#include "../msproviders/contiguousms.h"
#include "../msproviders/msdatadescription.h"

#include "facetstitching.h"

#include <aocommon/fits/fitswriter.h>
#include <aocommon/image.h>
#include <aocommon/logger.h>
#include <aocommon/uvector.h>
#include <aocommon/units/angle.h>

#include <schaapcommon/facets/facetimage.h>
#include <schaapcommon/math/restoreimage.h>
#include <schaapcommon/fitters/nlplfitter.h>

#include <fftw3.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <ranges>

#ifdef __GLIBC__
#include <malloc.h>
#endif

using aocommon::CoordinateSystem;
using aocommon::Image;
using aocommon::Logger;
using aocommon::Polarization;
using aocommon::PolarizationEnum;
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

ImagingTable::Groups FilterGroupsForPolarization(ImagingTable::Groups groups,
                                                 PolarizationEnum polarization) {
  std::ranges::filter_view filtered_view(groups, [polarization](const ImagingTable::Group& group) {
    return !group.empty() && group.front()->polarization == polarization;
  });
  return ImagingTable::Groups(filtered_view.begin(), filtered_view.end());
}
}  // namespace

WSClean::WSClean()
    : _globalSelection(),
      _inversionWatch(false),
      _predictingWatch(false),
      _deconvolutionWatch(false),
      is_first_inversion_job_(true),
      _majorIterationNr(0),
      psf_images_(),
      _modelImages(),
      residual_images_(),
      _deconvolution(),
      _ddPsfCount(0),
      _lastStartTime(0.0) {}

WSClean::~WSClean() = default;

void WSClean::loadExistingImage(size_t facet_group_size, ImagingTableEntry& entry, bool isPSF) {
  if (isPSF)
    Logger::Info << "Loading existing PSF from disk...\n";
  else
    Logger::Info << "Loading existing dirty image from disk...\n";

  std::string name;
  if (isPSF) {
    Settings modifiedSettings(_settings);
    modifiedSettings.prefixName = _settings.reusePsfPrefix;
    name = ImageFilename::GetPSFPrefix(modifiedSettings, entry.outputChannelIndex,
                                       entry.outputIntervalIndex) +
           "-psf.fits";
  } else {
    Settings modifiedSettings(_settings);
    modifiedSettings.prefixName = _settings.reuseDirtyPrefix;
    name = ImageFilename::GetPrefix(modifiedSettings, entry.polarization, entry.outputChannelIndex,
                                    entry.outputIntervalIndex, false) +
           "-dirty.fits";
  }
  aocommon::FitsReader reader(name);
  if (reader.ImageWidth() != _settings.trimmedImageWidth ||
      reader.ImageHeight() != _settings.trimmedImageHeight)
    throw std::runtime_error(
        "Image width and height of reused PSF don't match with given settings");
  Image image(reader.ImageWidth(), reader.ImageHeight());
  reader.Read(image.Data());

  const size_t channel_index = entry.outputChannelIndex;
  OutputChannelInfo& channel_info = _infoPerChannel[channel_index];

  entry.imageWeight = reader.ReadDoubleKey("WSCIMGWG");
  channel_info.weight = entry.imageWeight;
  reader.ReadDoubleKeyIfExists("WSCVWSUM", channel_info.visibilityWeightSum);
  double n_visibilities = channel_info.visibilityCount;
  reader.ReadDoubleKeyIfExists("WSCNVIS", n_visibilities);
  channel_info.visibilityCount = static_cast<size_t>(n_visibilities);
  reader.ReadDoubleKeyIfExists("WSCENVIS", channel_info.effectiveVisibilityCount);
  reader.ReadDoubleKeyIfExists("WSCNORMF", channel_info.normalizationFactor);
  entry.normalizationFactor = channel_info.normalizationFactor;

  if (isPSF) {
    processFullPSF(image, entry);

    psf_images_->SetWSCFitsWriter(createWSCFitsWriter(entry, false, false));
    psf_images_->Store(image.Data(), *_settings.polarizations.begin(), channel_index, false);
  } else {
    // maxFacetGroupIndex is always 1
    const size_t maxFacetGroupIndex = 1;
    initializeModelImages(facet_group_size, entry, *_settings.polarizations.begin(),
                          maxFacetGroupIndex);
    residual_images_->SetWSCFitsWriter(
        createWSCFitsWriter(entry, *_settings.polarizations.begin(), false, false));
    for (size_t imageIndex = 0; imageIndex != entry.imageCount; ++imageIndex) {
      const bool isImaginary = (imageIndex == 1);
      WSCFitsWriter writer(
          createWSCFitsWriter(entry, *_settings.polarizations.begin(), isImaginary, false));
      residual_images_->Store(image, *_settings.polarizations.begin(), channel_index, isImaginary);
      if (_settings.isDirtySaved) {
        Logger::Info << "Writing dirty image...\n";
        writer.WriteImage("dirty.fits", image);
      }
    }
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
    std::lock_guard<std::mutex> lock(_infoForMFSMutex);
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

void WSClean::processFullPSF(Image& image, const ImagingTableEntry& entry) {
  const size_t channel_index = entry.outputChannelIndex;
  FullPsfInfo psf;
  psf.facet_index = entry.facetIndex;
  psf.facet = entry.facet.get();
  psf.is_dd_psf = entry.isDdPsf;
  psf.spectral_index_correction = entry.siCorrection;
  psf.channel_index = channel_index;
  psf.interval_index = entry.outputIntervalIndex;
  const auto create_writer = [&](const OutputChannelInfo& info) {
    return createWSCFitsWriter(entry, info, false, false);
  };
  const bool is_fit_stored =
      ProcessFullPsf(_settings, psf, create_writer, image, _infoPerChannel[channel_index]);
  if (is_fit_stored) {
    std::lock_guard<std::mutex> lock(_infoForMFSMutex);
    _infoForMFS.centralPsfIndex = entry.facetIndex;
  }
}

void WSClean::stitchFacets(const ImagingTable& table, CachedImageSet& image_cache,
                           StitchImageType type) {
  StitchFacetsConfig config{
      _facetCount,
      &_settings,
      &_infoPerChannel,
      [&](const ImagingTableEntry& entry, PolarizationEnum polarization, size_t max_facet_group) {
        initializeModelImages(_facetCount, entry, polarization, max_facet_group);
      },
      [&](Image& image, const ImagingTableEntry& entry) { processFullPSF(image, entry); },
      [&](const ImagingTableEntry& entry, bool is_imaginary, bool is_model) {
        return createWSCFitsWriter(entry, is_imaginary, is_model);
      },
      [&](const ImagingTableEntry& entry, PolarizationEnum polarization, bool is_imaginary,
          bool is_model) {
        return createWSCFitsWriter(entry, polarization, is_imaginary, is_model);
      }};
  StitchFacets(table, image_cache, type, config);
}

void WSClean::ImageMain(ImagingTable::Group& facet_group, bool isFirstInversion,
                        bool updateBeamInfo) {
  std::vector<std::unique_ptr<AverageBeam>> average_beams;
  if (!isFirstInversion && griddingUsesATerms()) {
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

    if (isFirstInversion && griddingUsesATerms()) {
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
      _settings.gridderType == GridderType::IDG && _settings.polarizations.size() != 1;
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
      width = _settings.trimmedImageWidth;
      height = _settings.trimmedImageHeight;
    }

    std::vector<PolarizationEnum> polarizations;
    if (is_full_stokes)
      polarizations.assign(_settings.polarizations.begin(), _settings.polarizations.end());
    else
      polarizations = {entry->polarization};

    std::vector<Image> entry_model_images;
    entry_model_images.reserve(polarizations.size());
    for (PolarizationEnum& polarization : polarizations) {
      entry_model_images.emplace_back(width, height);
      bool is_yx = polarization == Polarization::YX;
      const PolarizationEnum loadPol = is_yx ? Polarization::XY : polarization;
      _modelImages.LoadFacet(entry_model_images.back().Data(), loadPol, entry->outputChannelIndex,
                             entry->facetIndex, entry->facet.get(), false);
      if (Polarization::IsComplex(polarization)) {  // XY or YX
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
    return ReadObservationInfo(ms, _settings.fieldIds[0]);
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
  if (_settings.hasShift) {
    aocommon::ImageCoordinates::RaDecToLM(_settings.shiftRA, _settings.shiftDec,
                                          _observationInfo.phaseCentreRA,
                                          _observationInfo.phaseCentreDec, l_shift, m_shift);
  }
  return std::make_pair(l_shift, m_shift);
}

void WSClean::RunClean() {
  _observationInfo = getObservationInfo();
  std::tie(_l_shift, _m_shift) = getLMShift();

  const bool make_square =
      _settings.gridderType == GridderType::IDG || _settings.gridderType == GridderType::FacetIDG;
  std::vector<std::shared_ptr<schaapcommon::facets::Facet>> facets = FacetReader::ReadFacets(
      _settings.facetRegionFilename, _settings.trimmedImageWidth, _settings.trimmedImageHeight,
      _settings.pixelScaleX, _settings.pixelScaleY, _observationInfo.phaseCentreRA,
      _observationInfo.phaseCentreDec, _l_shift, _m_shift, _settings.imagePadding, make_square,
      _settings.GetFeatherSize());
  _facetCount = facets.size();

  std::vector<std::shared_ptr<schaapcommon::facets::Facet>> dd_psfs;
  if (_settings.ddPsfGridWidth > 1 || _settings.ddPsfGridHeight > 1) {
    const schaapcommon::facets::Facet::InitializationData facet_data =
        CreateFacetInitializationData(
            _settings.trimmedImageWidth, _settings.trimmedImageHeight, _settings.pixelScaleX,
            _settings.pixelScaleY, _observationInfo.phaseCentreRA, _observationInfo.phaseCentreDec,
            _l_shift, _m_shift, _settings.imagePadding, make_square, 0);
    dd_psfs = CreateFacetGrid(facet_data, _settings.ddPsfGridWidth, _settings.ddPsfGridHeight);
  }
  _ddPsfCount = dd_psfs.size();

  schaapcommon::facets::PixelPosition centerPixel(_settings.trimmedImageWidth / 2,
                                                  _settings.trimmedImageHeight / 2);
  const bool hasCenter = std::any_of(
      facets.begin(), facets.end(),
      [&centerPixel](const std::shared_ptr<schaapcommon::facets::Facet>& facet) {
        // Point-in-poly test only evaluated if bounding box does
        // contain the centerPixel
        return facet->GetTrimmedBoundingBox().Contains(centerPixel) && facet->Contains(centerPixel);
      });

  // FIXME: raise warning if facets do not cover the entire image, see AST-429

  // Center pixel should be present in one of the facets for the deconvolution
  if (!facets.empty() && _settings.deconvolutionIterationCount > 0 && !hasCenter) {
    throw std::runtime_error(
        "The center pixel of the full image is not found in one of the facets. "
        "Make sure your facet file defines a facet that covers the center "
        "pixel of the main image.");
  }

  MSSelection fullSelection = _settings.GetMSSelection();

  for (size_t intervalIndex = 0; intervalIndex != _settings.intervalsOut; ++intervalIndex) {
    makeImagingTable(intervalIndex);
    if (!facets.empty()) updateFacetsInImagingTable(facets, false);
    if (!dd_psfs.empty()) updateFacetsInImagingTable(dd_psfs, true);

    _globalSelection = selectInterval(fullSelection, intervalIndex);

    _msHelper = std::make_unique<MsHelper>(_settings, _globalSelection, _msBands);
    if (!in_memory_data_.empty()) {
      assert(_settings.inMemoryData);
      _msHelper->SetInMemoryData(std::move(in_memory_data_));
    }

    // Read reordered files if the option reuse-reordered is
    // specified.
    if (_settings.reuseReorder)
      _msHelper->ReuseReorderedFiles(_imagingTable);
    else if (_settings.inMemoryData)
      _msHelper->PrepareInMemoryData(_imagingTable, false);
    else if (_settings.doReorder)
      _msHelper->PerformReordering(_imagingTable, false);

    _infoPerChannel.assign(
        _settings.channelsOut,
        OutputChannelInfo(std::max<size_t>(1, _facetCount), std::max<size_t>(1, _ddPsfCount)));

    _imageWeightCache = createWeightCache();

    if (_settings.mfWeighting) {
      InitializeMfWeights(_settings, _imagingTable, *_imageWeightCache, *_msHelper);
    }
    _griddingJobFactory = std::make_unique<GriddingJobFactory>(
        *_msHelper, _settings, _observationInfo, _l_shift, _m_shift, _imagingTable.EntryCount(),
        &_infoPerChannel);
    job_scheduler_ = JobScheduler::Make(_settings);
    std::unique_ptr<PrimaryBeam> primaryBeam;
    for (size_t groupIndex = 0; groupIndex != _imagingTable.IndependentGroupCount(); ++groupIndex) {
      ImagingTable group = _imagingTable.GetIndependentGroup(groupIndex);
      runIndependentGroup(group, primaryBeam);
    }

    // The PSF and residual caches are owned by the job scheduler.
    psf_images_ = nullptr;
    residual_images_ = nullptr;
    job_scheduler_.reset();
    _griddingJobFactory.reset();
    // Resetting the MsHelper will destroy its reordered ms handles and
    // thereby clear the temporary files if -save-reordered is not present.
    _msHelper.reset();

    if (_settings.channelsOut > 1) {
      for (PolarizationEnum pol : _settings.polarizations) {
        bool psfWasMade = (_settings.deconvolutionIterationCount > 0 || _settings.makePSF ||
                           _settings.makePSFOnly) &&
                          pol == *_settings.polarizations.begin();

        if (psfWasMade) {
          const size_t n_directions = _ddPsfCount ? _ddPsfCount : 1;
          Logger::Debug << "Using PSF index " << _infoForMFS.centralPsfIndex
                        << " for MF restoring beam fitting.\n";
          for (size_t direction = 0; direction != n_directions; ++direction) {
            std::optional<size_t> dd_psf_dir =
                _ddPsfCount ? std::optional<size_t>(direction) : std::nullopt;
            OutputChannelInfo mfs_info = _infoForMFS;
            math::MakeMFSImage(_settings, _infoPerChannel, mfs_info, "psf", intervalIndex, pol,
                               ImageFilenameType::Psf, dd_psf_dir);
            if (_settings.savePsfPb)
              math::MakeMFSImage(_settings, _infoPerChannel, mfs_info, "psf-pb", intervalIndex, pol,
                                 ImageFilenameType::Psf, dd_psf_dir);
            if (direction == _infoForMFS.centralPsfIndex || _ddPsfCount == 0) {
              _infoForMFS = mfs_info;
            }
          }
        }
        if (griddingUsesATerms()) {
          math::MakeMFSImage(_settings, _infoPerChannel, _infoForMFS, "", intervalIndex, pol,
                             ImageFilenameType::Beam);
          // When faceting without beam, no beam images are stored, so skip
          // making the MFS beams in this case. In all other cases with beam, do
          // make them:
        } else if (usesBeam() &&
                   (_settings.facetSolutionFiles.empty() || _settings.applyFacetBeam)) {
          // The (complex valued but Hermitian) Mueller matrices are stored with
          // 16 elements:
          constexpr size_t n_matrix_elements = 16;
          for (size_t beam_index = 0; beam_index != n_matrix_elements; ++beam_index) {
            math::MakeMFSImage(_settings, _infoPerChannel, _infoForMFS, std::to_string(beam_index),
                               intervalIndex, pol, ImageFilenameType::Beam);
          }
        }

        if (!(pol == Polarization::YX && _settings.polarizations.count(Polarization::XY) != 0) &&
            !_settings.makePSFOnly) {
          if (_settings.isDirtySaved)
            math::MakeMFSImage(_settings, _infoPerChannel, _infoForMFS, "dirty", intervalIndex, pol,
                               ImageFilenameType::Normal);
          if (_settings.deconvolutionIterationCount == 0) {
            math::MakeMFSImage(_settings, _infoPerChannel, _infoForMFS, "image", intervalIndex, pol,
                               ImageFilenameType::Normal);
            if (usesBeam())
              math::MakeMFSImage(_settings, _infoPerChannel, _infoForMFS, "image-pb", intervalIndex,
                                 pol, ImageFilenameType::Normal);
          } else {
            math::MakeMFSImage(_settings, _infoPerChannel, _infoForMFS, "residual", intervalIndex,
                               pol, ImageFilenameType::Normal);
            math::MakeMFSImage(_settings, _infoPerChannel, _infoForMFS, "model", intervalIndex, pol,
                               ImageFilenameType::Normal);
            math::RenderMFSImage(_settings, _infoForMFS, intervalIndex, pol, false, false);
            if (usesBeam()) {
              math::MakeMFSImage(_settings, _infoPerChannel, _infoForMFS, "residual-pb",
                                 intervalIndex, pol, ImageFilenameType::Normal);
              math::MakeMFSImage(_settings, _infoPerChannel, _infoForMFS, "model-pb", intervalIndex,
                                 pol, ImageFilenameType::Normal);
              math::RenderMFSImage(_settings, _infoForMFS, intervalIndex, pol, false, true);
            }
          }
          if (Polarization::IsComplex(pol)) {
            if (_settings.isDirtySaved)
              math::MakeMFSImage(_settings, _infoPerChannel, _infoForMFS, "dirty", intervalIndex,
                                 pol, ImageFilenameType::Imaginary);
            if (_settings.deconvolutionIterationCount == 0) {
              math::MakeMFSImage(_settings, _infoPerChannel, _infoForMFS, "image", intervalIndex,
                                 pol, ImageFilenameType::Imaginary);
              if (usesBeam())
                math::MakeMFSImage(_settings, _infoPerChannel, _infoForMFS, "image-pb",
                                   intervalIndex, pol, ImageFilenameType::Imaginary);
            } else {
              math::MakeMFSImage(_settings, _infoPerChannel, _infoForMFS, "residual", intervalIndex,
                                 pol, ImageFilenameType::Imaginary);
              math::MakeMFSImage(_settings, _infoPerChannel, _infoForMFS, "model", intervalIndex,
                                 pol, ImageFilenameType::Imaginary);
              math::RenderMFSImage(_settings, _infoForMFS, intervalIndex, pol, true, false);
              if (usesBeam()) {
                math::MakeMFSImage(_settings, _infoPerChannel, _infoForMFS, "residual-pb",
                                   intervalIndex, pol, ImageFilenameType::Imaginary);
                math::MakeMFSImage(_settings, _infoPerChannel, _infoForMFS, "model-pb",
                                   intervalIndex, pol, ImageFilenameType::Imaginary);
                math::RenderMFSImage(_settings, _infoForMFS, intervalIndex, pol, true, true);
              }
            }
          }
        }
      }
    }
  }
}

std::unique_ptr<ImageWeightCache> WSClean::createWeightCache() {
  std::unique_ptr<ImageWeightCache> cache(new ImageWeightCache(
      _settings.weightMode, _settings.paddedImageWidth, _settings.paddedImageHeight,
      _settings.pixelScaleX, _settings.pixelScaleY, _settings.minUVInLambda,
      _settings.maxUVInLambda, _settings.rankFilterLevel, _settings.rankFilterSize,
      _settings.useWeightsAsTaper));
  cache->SetTaperInfo(_settings.gaussianTaperBeamSize, _settings.tukeyTaperInLambda,
                      _settings.tukeyInnerTaperInLambda, _settings.edgeTaperInLambda,
                      _settings.edgeTukeyTaperInLambda);
  return cache;
}

void WSClean::RunPredict() {
  // When facets are used, the initialization of the imaging table and the
  // facets depend on eachother. We therefore use this approach:
  // 1. Count the number of facets and store in _facetCount.
  // 2. Create the imaging table using _facetCount and set the facet index in
  //    the imaging table entries. Each interval loop iteration creates a new
  //    imaging table.
  // 3. Read the image size and pixel scale from the input fits file
  //    corresponding to the first imaging table entry. This way, the user does
  //    not have to specify these values on the command line.
  // 4. In the first interval loop iteration, update the settings using the
  //    values from the input fits file. In subsequent iterations, check if the
  //    image size and pixel scale match the existing settings.
  // 5. In the first interval loop iteration, create the facets using the new
  //    settings. In subsequent iterations, the settings do not change so
  //    recreating the facets is not needed.
  // 6. Set the facets and related properties in the imaging table entries,
  //    using the existing facet index in the entries.

  assert(!_deconvolution.has_value());
  _observationInfo = getObservationInfo();
  std::vector<std::shared_ptr<schaapcommon::facets::Facet>> facets;
  _facetCount = FacetReader::CountFacets(_settings.facetRegionFilename);
  std::tie(_l_shift, _m_shift) = getLMShift();

  MSSelection fullSelection = _settings.GetMSSelection();

  for (size_t intervalIndex = 0; intervalIndex != _settings.intervalsOut; ++intervalIndex) {
    makeImagingTable(intervalIndex);
    _globalSelection = selectInterval(fullSelection, intervalIndex);

    _infoPerChannel.assign(_settings.channelsOut,
                           OutputChannelInfo(std::max<size_t>(1, _facetCount), 0));

    _msHelper = std::make_unique<MsHelper>(_settings, _globalSelection, _msBands);
    if (_settings.reuseReorder)
      _msHelper->ReuseReorderedFiles(_imagingTable);
    else if (_settings.doReorder)
      _msHelper->PerformReordering(_imagingTable, true);

    _griddingJobFactory = std::make_unique<GriddingJobFactory>(
        *_msHelper, _settings, _observationInfo, _l_shift, _m_shift, _imagingTable.EntryCount(),
        &_infoPerChannel);

    if (_facetCount != 0) {
      std::string prefix = ImageFilename::GetPrefix(_settings, _imagingTable[0].polarization,
                                                    _imagingTable[0].outputChannelIndex,
                                                    _imagingTable[0].outputIntervalIndex, false);
      aocommon::FitsReader reader(prefix + PredictModelFileSuffix());
      overrideImageSettings(reader);
      if (intervalIndex == 0) {
        const bool make_square = _settings.gridderType == GridderType::IDG ||
                                 _settings.gridderType == GridderType::FacetIDG;
        facets = FacetReader::ReadFacets(
            _settings.facetRegionFilename, _settings.trimmedImageWidth,
            _settings.trimmedImageHeight, _settings.pixelScaleX, _settings.pixelScaleY,
            _observationInfo.phaseCentreRA, _observationInfo.phaseCentreDec, _l_shift, _m_shift,
            _settings.imagePadding, make_square, _settings.GetFeatherSize());

        // FIXME: raise warning if facets do not cover the entire image, see
        // AST-429
      }

      if (!_settings.selectedFacets.empty()) applyFacetSelection(facets);
      updateFacetsInImagingTable(facets, false);
    }

    job_scheduler_ = JobScheduler::Make(_settings);
    predictGroup(_imagingTable);
    // The PSF and residual caches are owned by the job scheduler.
    psf_images_ = nullptr;
    residual_images_ = nullptr;
    job_scheduler_.reset();
  }
}

void WSClean::DrawModel() {
  double phase_centre_ra = 0.0;
  double phase_centre_dec = 0.0;
  double l_shift = 0.0;
  double m_shift = 0.0;

  if (_settings.useManualPhaseCentre) {
    phase_centre_ra = _settings.drawnPhaseCentreRA;
    phase_centre_dec = _settings.drawnPhaseCentreDec;
  } else if (_settings.filenames.size() != 0) {
    _observationInfo = getObservationInfo();
    phase_centre_ra = _observationInfo.phaseCentreRA;
    phase_centre_dec = _observationInfo.phaseCentreDec;

    std::tie(l_shift, m_shift) = getLMShift();
  } else {
    throw std::runtime_error("No phase centre is provided.");
  }

  CoordinateSystem cs;
  cs.width = _settings.trimmedImageWidth;
  cs.height = _settings.trimmedImageHeight;
  cs.ra = phase_centre_ra;
  cs.dec = phase_centre_dec;
  cs.dl = _settings.pixelScaleX;
  cs.dm = _settings.pixelScaleY;
  cs.l_shift = l_shift;
  cs.m_shift = m_shift;

  fftwf_make_planner_thread_safe();

  std::vector<Image> images = math::RenderSubPixelModel(
      _settings.inputSkyModelFilename, cs, _settings.drawnSkyModelFrequency,
      _settings.drawnSkyModelBandwidth, _settings.sincWindowSize, _settings.drawnSpectralTermCount,
      _settings.memFraction, _settings.absMemLimit);

  for (size_t image_index = 0; image_index < images.size(); ++image_index) {
    std::string fits_filename = _settings.prefixName;
    fits_filename += "-term-" + std::to_string(image_index) + ".fits";

    aocommon::FitsWriter fits_writer;
    fits_writer.SetImageDimensions(cs.width, cs.height, cs.ra, cs.dec, cs.dl, cs.dm);
    fits_writer.SetPhaseCentreShift(cs.l_shift, cs.m_shift);
    fits_writer.SetFrequency(_settings.drawnSkyModelFrequency, _settings.drawnSkyModelBandwidth);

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
  _modelImages.Initialize(modelWriter, _settings.polarizations.size(), _settings.channelsOut,
                          _facetCount, _settings.prefixName + "-model");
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
                                 _settings.prefixName + "-scalar-beam");
    _matrixBeamImages.Initialize(writer, 2, groupTable.SquaredGroups().size(), image_count,
                                 _settings.prefixName + "-matrix-beam");
  }

  _inversionWatch.Start();
  const bool doMakePSF =
      _settings.deconvolutionIterationCount > 0 || _settings.makePSF || _settings.makePSFOnly;
  const bool doMakeDdPsf =
      doMakePSF && (_settings.ddPsfGridHeight > 1 || _settings.ddPsfGridWidth > 1);

  if (doMakePSF) {
    ImagingTable::Groups facet_groups = groupTable.FacetGroups([&](const ImagingTableEntry& entry) {
      const bool is_first_polarization = entry.polarization == *_settings.polarizations.begin();
      return (entry.isDdPsf == doMakeDdPsf) && is_first_polarization;
    });
    StartJobSchedulerForFacetGroups(facet_groups, _settings, job_scheduler_.get(),
                                    GriddingJob::Invert);
    if (_settings.reusePsf) {
      for (ImagingTable::Group& facet_group : facet_groups) {
        loadExistingImage(facet_group.size(), *facet_group.front(), true);
      }
    } else {
      for (ImagingTable::Group& facet_group : facet_groups) {
        ImagePsf(std::move(facet_group));
      }
      is_first_inversion_job_ = false;
    }
    job_scheduler_->Finish();

    if (!doMakeDdPsf && !_settings.reusePsf) {
      stitchFacets(groupTable, *psf_images_, StitchImageType::kPSF);
    }
  }

  if (!_settings.makePSFOnly) {
    runFirstInversions(groupTable, primaryBeam);
  }

  _inversionWatch.Pause();

  if (!_settings.makePSFOnly) {
    runMajorIterations(groupTable, primaryBeam);
  }

  Logger::Info << "Inversion: " << _inversionWatch.ToString()
               << ", prediction: " << _predictingWatch.ToString()
               << ", deconvolution: " << _deconvolutionWatch.ToString() << '\n';
}

void WSClean::saveRestoredImagesForGroup(const ImagingTable::Group& group,
                                         std::unique_ptr<PrimaryBeam>& primaryBeam) const {
  const ImagingTableEntry& tableEntry = *group.front();
  assert(tableEntry.facetIndex == 0);

  // Restore model to residual and save image
  const size_t channel_index = tableEntry.outputChannelIndex;
  const OutputChannelInfo& channel_info = _infoPerChannel[channel_index];

  PolarizationEnum curPol = tableEntry.polarization;
  for (size_t imageIter = 0; imageIter != tableEntry.imageCount; ++imageIter) {
    bool isImaginary = (imageIter == 1);
    WSCFitsWriter writer(createWSCFitsWriter(tableEntry, isImaginary, false));
    Image restoredImage(_settings.trimmedImageWidth, _settings.trimmedImageHeight);
    residual_images_->Load(restoredImage.Data(), curPol, channel_index, isImaginary);

    if (_settings.deconvolutionIterationCount != 0)
      writer.WriteImage("residual.fits", restoredImage);

    if (_settings.isUVImageSaved) saveUVImage(restoredImage, tableEntry, isImaginary, "uv");

    Image modelImage(_settings.trimmedImageWidth, _settings.trimmedImageHeight);
    _modelImages.Load(modelImage.Data(), curPol, channel_index, isImaginary);
    double beamMaj = channel_info.beamMaj;
    double beamMin, beamPA;
    std::string beamStr;
    if (std::isfinite(beamMaj)) {
      beamMin = channel_info.beamMin;
      beamPA = channel_info.beamPA;
      beamStr = "(beam=" + Angle::ToNiceString(beamMin) + "-" + Angle::ToNiceString(beamMaj) +
                ", PA=" + Angle::ToNiceString(beamPA) + ")";
    } else {
      beamStr = "(beam is neither fitted nor estimated -- using delta scales!)";
      beamMaj = 0.0;
      beamMin = 0.0;
      beamPA = 0.0;
    }
    Logger::Info << "Rendering sources to restored image " + beamStr + "... ";
    Logger::Info.Flush();
    schaapcommon::math::RestoreImage(restoredImage.Data(), modelImage.Data(),
                                     _settings.trimmedImageWidth, _settings.trimmedImageHeight,
                                     beamMaj, beamMin, beamPA, _settings.pixelScaleX,
                                     _settings.pixelScaleY);
    Logger::Info << "DONE\n";
    modelImage.Reset();

    Logger::Info << "Writing restored image... ";
    Logger::Info.Flush();
    writer.WriteImage("image.fits", restoredImage);
    Logger::Info << "DONE\n";
    restoredImage.Reset();

    const bool has_facet_solutions = !_settings.facetSolutionFiles.empty();
    ImageFilename imageName = ImageFilename(channel_index, tableEntry.outputIntervalIndex);

    // Checking for the _last_ polarization ensures that all images are
    // available before applying the primarybeam
    if (curPol == *_settings.polarizations.rbegin()) {
      if (griddingUsesATerms()) {
        IdgMsGridder::SavePBCorrectedImages(writer.Writer(), imageName, "image", _settings);
        if (_settings.savePsfPb)
          IdgMsGridder::SavePBCorrectedImages(writer.Writer(), imageName, "psf", _settings);
        if (_settings.deconvolutionIterationCount != 0) {
          IdgMsGridder::SavePBCorrectedImages(writer.Writer(), imageName, "residual", _settings);
          IdgMsGridder::SavePBCorrectedImages(writer.Writer(), imageName, "model", _settings);
        }
      } else if (_settings.applyPrimaryBeam || _settings.applyFacetBeam || has_facet_solutions) {
        if (has_facet_solutions)
          primaryBeam->CorrectBeamForFacetGain(imageName, group, channel_info);
        primaryBeam->CorrectImages(writer.Writer(), imageName, "image");
        if (_settings.savePsfPb) primaryBeam->CorrectImages(writer.Writer(), imageName, "psf");
        if (_settings.deconvolutionIterationCount != 0) {
          primaryBeam->CorrectImages(writer.Writer(), imageName, "residual");
          primaryBeam->CorrectImages(writer.Writer(), imageName, "model");
        }
      }
    }
  }
}

void WSClean::writeFirstResidualImages(const ImagingTable& groupTable) const {
  Logger::Info << "Writing first iteration image(s)...\n";
  Image ptr(_settings.trimmedImageWidth, _settings.trimmedImageHeight);
  for (const ImagingTableEntry& entry : groupTable) {
    size_t ch = entry.outputChannelIndex;
    if (entry.polarization == Polarization::YX) {
      residual_images_->Load(ptr.Data(), Polarization::XY, ch, true);
      WSCFitsWriter writer(createWSCFitsWriter(entry, Polarization::XY, true, false));
      writer.WriteImage("first-residual.fits", ptr);
    } else {
      residual_images_->Load(ptr.Data(), entry.polarization, ch, false);
      WSCFitsWriter writer(createWSCFitsWriter(entry, false, false));
      writer.WriteImage("first-residual.fits", ptr);
    }
  }
}

void WSClean::WriteModelImages(const ImagingTable::Groups& facet_groups) const {
  Logger::Info << "Writing model image...\n";
  Image ptr(_settings.trimmedImageWidth, _settings.trimmedImageHeight);
  for (const ImagingTable::Group& group : facet_groups) {
    const ImagingTableEntry& entry = *group.front();
    size_t ch = entry.outputChannelIndex;
    if (entry.polarization == Polarization::YX) {
      _modelImages.Load(ptr.Data(), Polarization::XY, ch, true);
      WSCFitsWriter writer(createWSCFitsWriter(entry, Polarization::XY, true, true));
      writer.WriteImage("model.fits", ptr);
    } else {
      _modelImages.Load(ptr.Data(), entry.polarization, ch, false);
      WSCFitsWriter writer(createWSCFitsWriter(entry, false, true));
      writer.WriteImage("model.fits", ptr);
    }
  }
}

void WSClean::partitionModelIntoFacets(const ImagingTable::Groups& facetGroups,
                                       bool isPredictOnly) {
  if (_facetCount != 0) {
    Logger::Info << "Clipping model image into facets...\n";
    // Allocate full image
    Image fullImage(_settings.trimmedImageWidth, _settings.trimmedImageHeight);
    // Initialize FacetImage with properties of stitched image, always
    // stitch facets for 1 spectral term.
    schaapcommon::facets::FacetImage facetImage(_settings.trimmedImageWidth,
                                                _settings.trimmedImageHeight, 1);
    for (const ImagingTable::Group& facetGroup : facetGroups) {
      const size_t imageCount = facetGroup.front()->imageCount;
      _modelImages.Load(fullImage.Data(), facetGroup.front()->polarization,
                        facetGroup.front()->outputChannelIndex, false);
      for (size_t imageIndex = 0; imageIndex != imageCount; ++imageIndex) {
        partitionSingleGroup(facetGroup, imageIndex, _modelImages, fullImage, facetImage,
                             isPredictOnly);
      }
    }
  }
}

void WSClean::partitionSingleGroup(const ImagingTable::Group& facetGroup, size_t imageIndex,
                                   CachedImageSet& imageCache, const Image& fullImage,
                                   schaapcommon::facets::FacetImage& facetImage,
                                   bool isPredictOnly) {
  const bool isImaginary = (imageIndex == 1);
  for (const std::shared_ptr<ImagingTableEntry>& facetEntry : facetGroup) {
    const size_t channelIndex = facetEntry->outputChannelIndex;
    facetImage.SetFacet(*facetEntry->facet, true);
    facetImage.CopyToFacet({fullImage.Data()});
    if (!isPredictOnly) {
      if (_settings.UseFacetCorrections()) {
        // Before deconvolution, the images are converted to 'flat noise' image
        // by multiplying them with the sqrt(average squared correction). This
        // is undone here to convert the model image back to flat gain.
        const double factor = _infoPerChannel[channelIndex]
                                  .averageFacetCorrection[facetEntry->facetIndex]
                                  .GetStokesIValue();
        facetImage *= 1.0 / std::sqrt(factor);
      }
    }
    imageCache.StoreFacet(facetImage, facetEntry->polarization, channelIndex,
                          facetEntry->facetIndex, isImaginary);
  }
}

void WSClean::initializeModelImages(size_t facet_group_size, const ImagingTableEntry& entry,
                                    PolarizationEnum polarization, size_t maxFacetGroupIndex) {
  _modelImages.SetWSCFitsWriter(createWSCFitsWriter(entry, polarization, false, true));

  if (_settings.continuedRun) {
    readExistingModelImages(facet_group_size, entry, polarization, maxFacetGroupIndex);
  } else {
    // Set model to zero: already done if this is YX of XY/YX imaging combi
    if (!(polarization == Polarization::YX &&
          _settings.polarizations.count(Polarization::XY) != 0)) {
      Image modelImage(_settings.trimmedImageWidth, _settings.trimmedImageHeight, 0.0f);
      _modelImages.Store(modelImage, polarization, entry.outputChannelIndex, false);
      if (Polarization::IsComplex(polarization))
        _modelImages.Store(modelImage, polarization, entry.outputChannelIndex, true);
    }
  }
}

void WSClean::readExistingModelImages(size_t num_facets, const ImagingTableEntry& entry,
                                      PolarizationEnum polarization, size_t maxFacetGroupIndex) {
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
      // Do not reset model column for a continuedRun
      if (!_settings.continuedRun) {
        resetModelColumns(entry);
      }
      job_scheduler_->Finish();
      // Recreating the job scheduler destroys its image caches. This only
      // happens in predict mode, where these caches are not used.
      assert(!psf_images_ && !residual_images_);
      job_scheduler_ = JobScheduler::Make(_settings);
      StartJobSchedulerForFacetGroup(_settings, job_scheduler_.get(), GriddingJob::Predict,
                                     num_facets, getMaxNrMSProviders() * (maxFacetGroupIndex + 1));
    }

    if (!_imageWeightCache) {
      // The construction of the weight cache is delayed in prediction mode,
      // because only now the image size and scale is known.
      _imageWeightCache = createWeightCache();
      if (_settings.mfWeighting)
        InitializeMfWeights(_settings, _imagingTable, *_imageWeightCache, *_msHelper);
    }

    WSCFitsWriter writer(reader);
    _modelImages.SetWSCFitsWriter(writer);

    Image buffer(_settings.trimmedImageWidth, _settings.trimmedImageHeight);
    reader.Read(buffer.Data());
    for (size_t j = 0; j != _settings.trimmedImageWidth * _settings.trimmedImageHeight; ++j) {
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
  if (_settings.trimmedImageWidth == 0 && _settings.trimmedImageHeight == 0) {
    _settings.trimmedImageWidth = reader.ImageWidth();
    _settings.trimmedImageHeight = reader.ImageHeight();
    _settings.RecalculateDerivedDimensions();
    resetGridder = true;
  } else if (reader.ImageWidth() != _settings.trimmedImageWidth ||
             reader.ImageHeight() != _settings.trimmedImageHeight) {
    std::ostringstream msg;
    msg << "Inconsistent image size: dimensions of input image did not "
           "match, input: "
        << reader.ImageWidth() << " x " << reader.ImageHeight()
        << ", specified: " << _settings.trimmedImageWidth << " x " << _settings.trimmedImageHeight;
    throw std::runtime_error(msg.str());
  }

  if (reader.PixelSizeX() == 0.0 || reader.PixelSizeY() == 0.0)
    Logger::Warn << "Warning: input fits file misses the pixel size keywords.\n";
  else if (_settings.pixelScaleX == 0 && _settings.pixelScaleY == 0) {
    _settings.pixelScaleX = reader.PixelSizeX();
    _settings.pixelScaleY = reader.PixelSizeY();
    Logger::Debug << "Using pixel size of " << Angle::ToNiceString(_settings.pixelScaleX) << " x "
                  << Angle::ToNiceString(_settings.pixelScaleY) << ".\n";
    resetGridder = true;
  }
  // Check if image corresponds with image dimensions of the settings
  // Here I require the pixel scale to be accurate enough so that the image
  // is at most 1/10th pixel larger/smaller.
  else if (std::fabs(reader.PixelSizeX() - _settings.pixelScaleX) * _settings.trimmedImageWidth >
               0.1 * _settings.pixelScaleX ||
           std::fabs(reader.PixelSizeY() - _settings.pixelScaleY) * _settings.trimmedImageHeight >
               0.1 * _settings.pixelScaleY) {
    std::ostringstream msg;
    msg << "Inconsistent pixel size: pixel size of input image did not "
           "match. Input: "
        << reader.PixelSizeX() << " x " << reader.PixelSizeY()
        << ", specified: " << _settings.pixelScaleX << " x " << _settings.pixelScaleY;
    throw std::runtime_error(msg.str());
  }
  if (_settings.pixelScaleX == 0.0 || _settings.pixelScaleY == 0.0) {
    throw std::runtime_error(
        "Could not determine proper pixel size. The input image did not "
        "provide proper pixel size values, and no or an invalid -scale was "
        "provided to WSClean");
  }
  return resetGridder;
}

void WSClean::predictGroup(const ImagingTable& group_table) {
  const bool gridPolarizationsAtOnce =
      _settings.gridderType == GridderType::IDG && _settings.polarizations.size() != 1;

  ResetModelColumnsIfUsingFacets(group_table.FacetGroups());
  _predictingWatch.Start();

  const aocommon::PolarizationEnum first_polarization = *_settings.polarizations.begin();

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
    for (ImagingTable::Group& facet_group : facet_groups) {
      // For facet-based prediction: facet_group contains only a list of facets
      // from the same (full) image. The facet_group data for the full model image can
      // be inferred from the first entry in the facet_group table
      _modelImages.Initialize(createWSCFitsWriter(*facet_group.front(), false, true),
                              _settings.polarizations.size(), _settings.channelsOut, _facetCount,
                              _settings.prefixName + "-model");

      readExistingModelImages(facet_group.size(), *facet_group.front(),
                              facet_group.front()->polarization, group_table.MaxFacetGroupIndex());
      partitionModelIntoFacets({facet_group}, true);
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
  _predictingWatch.Pause();

  Logger::Info << "Inversion: " << _inversionWatch.ToString()
               << ", prediction: " << _predictingWatch.ToString()
               << ", cleaning: " << _deconvolutionWatch.ToString() << '\n';
}

void WSClean::ResetModelColumnsIfUsingFacets(const ImagingTable::Groups& facet_groups) {
  assert(!facet_groups.empty());
  if (_facetCount != 0) {
    for (const ImagingTable::Group& facet_group : facet_groups) {
      resetModelColumns(*facet_group.front());
    }
  }
}

void WSClean::resetModelColumns(const ImagingTableEntry& entry) {
  std::vector<MsListItem> ms_list = _msHelper->InitializeMsList(entry);
  for (auto& ms : ms_list) {
    ms.ms_description->GetProvider()->ResetModelColumn();
  }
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
    for (aocommon::PolarizationEnum polarization : _settings.polarizations) {
      facetGroupsQueue.emplace_back(groupTable.FacetGroups([&](const ImagingTableEntry& entry) {
        return !entry.isDdPsf && (entry.polarization == polarization);
      }));
    }
  }
  for (ImagingTable::Groups& facet_groups : facetGroupsQueue) {
    StartJobSchedulerForFacetGroups(facet_groups, _settings, job_scheduler_.get(),
                                    GriddingJob::Invert);
    for (ImagingTable::Group& facet_group : facet_groups) {
      runFirstInversionGroup(facet_group, primaryBeam);
    }
    job_scheduler_->Finish();
  }

  if (_settings.request_polarizations_at_once) {
    groupTable.AssignGridDataFromPolarization(*_settings.polarizations.begin());
  }
  if (!_settings.reuseDirty) stitchFacets(groupTable, *residual_images_, StitchImageType::kDirty);
}

void WSClean::runFirstInversionGroup(ImagingTable::Group& facet_group,
                                     std::unique_ptr<PrimaryBeam>& primaryBeam) {
  const bool doMakePSF =
      _settings.deconvolutionIterationCount > 0 || _settings.makePSF || _settings.makePSFOnly;

  for (const std::shared_ptr<ImagingTableEntry>& entry : facet_group) {
    const bool isLastPol = entry->polarization == *_settings.polarizations.rbegin();
    if (isLastPol) {
      ImageFilename imageName =
          ImageFilename(entry->outputChannelIndex, entry->outputIntervalIndex);
      if (_settings.applyPrimaryBeam || _settings.applyFacetBeam ||
          !_settings.facetSolutionFiles.empty()) {
        std::vector<MsListItem> msList = _msHelper->InitializeMsList(*entry);
        std::shared_ptr<ImageWeights> weights =
            InitializeWeights(_settings, *entry, msList, *_imageWeightCache);
        primaryBeam = std::make_unique<PrimaryBeam>(_settings);
        for (MsListItem& item : msList) primaryBeam->AddMS(std::move(item.ms_description));
        primaryBeam->SetPhaseCentre(_observationInfo.phaseCentreRA, _observationInfo.phaseCentreDec,
                                    _l_shift, _m_shift);
        // Only generate beam images for facetIndex == 0 in facet group
        if (entry->facetIndex == 0) {
          if (_settings.applyPrimaryBeam || _settings.applyFacetBeam) {
            primaryBeam->MakeOrReuse(imageName, *entry, std::move(weights), _settings.fieldIds[0]);
          } else {
            // This condition happens when no beam is constructed but facet
            // solutions have been applied. Make a unitary beam to be able to
            // apply the facet corrections later on.
            primaryBeam->MakeUnitary(*entry, imageName, _settings);
          }
        }
      }
    }
  }

  if (_settings.reuseDirty) {
    for (const std::shared_ptr<ImagingTableEntry>& entry : facet_group) {
      loadExistingImage(facet_group.size(), *entry, false);
    }
  } else {
    ImageMain(facet_group, true, !doMakePSF);
    // When facets are used, the model images are initialized inside stitchFacets()
    if (_facetCount == 0) {
      // With IDG, all polarizations are gridded at once and the group only
      // holds the first one, so the model images of all polarizations have to
      // be initialized.
      const bool is_full_stokes =
          _settings.gridderType == GridderType::IDG && _settings.polarizations.size() != 1;
      // maxFacetGroupIndex is always 1
      const size_t maxFacetGroupIndex = 1;
      for (const std::shared_ptr<ImagingTableEntry>& entry : facet_group) {
        if (is_full_stokes) {
          for (PolarizationEnum polarization : _settings.polarizations) {
            initializeModelImages(facet_group.size(), *entry, polarization, maxFacetGroupIndex);
          }
        } else {
          initializeModelImages(facet_group.size(), *entry, entry->polarization,
                                maxFacetGroupIndex);
        }
      }
    }
  }
}

void WSClean::runMajorIterations(ImagingTable& groupTable,
                                 std::unique_ptr<PrimaryBeam>& primaryBeam) {
  std::unique_ptr<radler::WorkTable> deconvolution_table = groupTable.CreateDeconvolutionTable(
      _settings.deconvolutionChannelCount, *psf_images_, _modelImages, *residual_images_);

  ImagingTable tableWithoutDdPsf(groupTable,
                                 [](const ImagingTableEntry& entry) { return !entry.isDdPsf; });

  ImagingTable::Groups facet_groups =
      tableWithoutDdPsf.FacetGroups([](const ImagingTableEntry& entry) { return true; });

  _deconvolution.emplace(_settings.GetRadlerSettings(), std::move(deconvolution_table),
                         minTheoreticalBeamSize(tableWithoutDdPsf));

  if (_settings.deconvolutionIterationCount > 0) {
    // Start major cleaning loop
    _majorIterationNr = 1;
    bool reachedMajorThreshold = false;
    do {
      _deconvolutionWatch.Start();
      _deconvolution->Perform(reachedMajorThreshold, _majorIterationNr);
      _deconvolutionWatch.Pause();
#ifdef __GLIBC__
      // The deconvolution threads free many large buffers inside glibc's
      // per-thread arenas. While the memory is available for WSClean, glibc
      // only returns free memory at the top of an arena to the OS, so without
      // this most of it stays mapped after deconvolution.
      malloc_trim(0);
#endif

      if (_majorIterationNr == 1 && _settings.deconvolutionMGain != 1.0 &&
          _settings.isFirstResidualSaved)
        writeFirstResidualImages(tableWithoutDdPsf);

      const bool is_finished = !reachedMajorThreshold;
      if (is_finished) {
        WriteModelImages(facet_groups);
      }

      const bool skip_iteration = is_finished && _settings.skipFinalIteration;
      // The model facets may still be necessary for writing facet-pb corrected
      // images; so even if skip_iteration == true, do the partitioning if facet
      // corrections are used.
      if (!skip_iteration || _settings.UseFacetCorrections()) {
        partitionModelIntoFacets(facet_groups, false);
      }
      if (_settings.deconvolutionMGain != 1.0 && !skip_iteration) {
        ResetModelColumnsIfUsingFacets(facet_groups);

        if (_settings.request_polarizations_at_once) {
          _predictingWatch.Start();
          const aocommon::PolarizationEnum first_polarization = *_settings.polarizations.begin();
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
          _predictingWatch.Pause();

          _inversionWatch.Start();
          StartJobSchedulerForFacetGroups(first_polarization_facet_groups, _settings,
                                          job_scheduler_.get(), GriddingJob::Invert);
          for (ImagingTable::Group& facet_group : first_polarization_facet_groups) {
            ImageMain(facet_group, false, false);
          }
          job_scheduler_->Finish();
          _inversionWatch.Pause();
        } else if (_settings.parallelize_polarizations) {
          _predictingWatch.Start();
          StartJobSchedulerForFacetGroups(
              facet_groups, _settings, job_scheduler_.get(), GriddingJob::Predict,
              getMaxNrMSProviders() * (tableWithoutDdPsf.MaxFacetGroupIndex() + 1));
          for (const ImagingTable::Group& facet_group : facet_groups) {
            Predict(facet_group);
          }
          job_scheduler_->Finish();
          _predictingWatch.Pause();

          _inversionWatch.Start();
          StartJobSchedulerForFacetGroups(facet_groups, _settings, job_scheduler_.get(),
                                          GriddingJob::Invert);
          for (ImagingTable::Group& facet_group : facet_groups) {
            ImageMain(facet_group, false, false);
          }
          job_scheduler_->Finish();
          _inversionWatch.Pause();
        } else {  // only parallelize channels
          _predictingWatch.Start();
          for (aocommon::PolarizationEnum polarization : _settings.polarizations) {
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
          _predictingWatch.Pause();

          _inversionWatch.Start();
          for (aocommon::PolarizationEnum polarization : _settings.polarizations) {
            ImagingTable::Groups polarization_facet_groups =
                FilterGroupsForPolarization(facet_groups, polarization);
            StartJobSchedulerForFacetGroups(polarization_facet_groups, _settings,
                                            job_scheduler_.get(), GriddingJob::Invert);
            for (ImagingTable::Group& facetGroup : polarization_facet_groups) {
              ImageMain(facetGroup, false, false);
            }
            job_scheduler_->Finish();
          }
          _inversionWatch.Pause();
        }
        stitchFacets(tableWithoutDdPsf, *residual_images_, StitchImageType::kOther);
      }

      ++_majorIterationNr;
    } while (reachedMajorThreshold);

    --_majorIterationNr;
    Logger::Info << _majorIterationNr << " major iterations were performed.\n";
  }

  if (_settings.applyFacetBeam && _settings.deconvolutionIterationCount != 0) {
    // The model facet images have already been corrected for their average gain
    // correction, so the full image can just be re-stitch from the facet images
    // to make the "fpb" facet corrected model images.
    stitchFacets(tableWithoutDdPsf, _modelImages, StitchImageType::kFacetPbModel);
  }

  for (const ImagingTable::Group& facet_group : facet_groups) {
    saveRestoredImagesForGroup(facet_group, primaryBeam);
  }

  if (_settings.saveSourceList) {
    std::unique_ptr<radler::WorkTable> deconvolution_table =
        tableWithoutDdPsf.CreateDeconvolutionTable(_settings.deconvolutionChannelCount,
                                                   *psf_images_, _modelImages, *residual_images_);
    ComponentListWriter componentListWriter(_settings, std::move(deconvolution_table));
    componentListWriter.SaveSourceList(*_deconvolution, _observationInfo.phaseCentreRA,
                                       _observationInfo.phaseCentreDec, _l_shift, _m_shift);
    if (usesBeam()) {
      componentListWriter.SavePbCorrectedSourceList(*_deconvolution, _observationInfo.phaseCentreRA,
                                                    _observationInfo.phaseCentreDec, _l_shift,
                                                    _m_shift);
      if (_settings.UseFacetCorrections()) {
        const std::vector<std::vector<double>> corrections =
            GetFacetPbCorrectionMap(_infoPerChannel);
        std::vector<double> weights(_infoPerChannel.size());
        for (size_t i = 0; i != _infoPerChannel.size(); ++i) weights[i] = _infoPerChannel[i].weight;
        componentListWriter.SaveFacetPbCorrectedSourceList(
            *_deconvolution, corrections, weights, _imagingTable, _observationInfo.phaseCentreRA,
            _observationInfo.phaseCentreDec, _l_shift, _m_shift);
      }
    }
  }

  _deconvolution->FreeDeconvolutionAlgorithms();
}

MSSelection WSClean::selectInterval(MSSelection& fullSelection, size_t intervalIndex) {
  if (_settings.intervalsOut == 1)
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
    if (_settings.intervalsOut > end_index - start_index) {
      std::ostringstream str;
      str << "Invalid interval selection: " << _settings.intervalsOut
          << " intervals requested, but measurement set has only " << end_index - start_index
          << " intervals.";
      throw std::runtime_error(str.str());
    }
    MSSelection newSelection(fullSelection);
    newSelection.SetInterval(
        start_index + (end_index - start_index) * intervalIndex / _settings.intervalsOut,
        start_index + (end_index - start_index) * (intervalIndex + 1) / _settings.intervalsOut);
    return newSelection;
  }
}

void WSClean::saveUVImage(const Image& image, const ImagingTableEntry& entry, bool isImaginary,
                          const std::string& prefix) const {
  WSCFitsWriter writer(createWSCFitsWriter(entry, isImaginary, false));
  SaveUvImage(image, _infoPerChannel[entry.outputChannelIndex].normalizationFactor, prefix, writer);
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
    if (!_settings.spectralWindows.empty()) {
      for (std::set<size_t>::iterator d = dataDescIds.begin(); d != dataDescIds.end();) {
        if (_settings.spectralWindows.find(_msBands[i].GetBandIndex(*d)) ==
            _settings.spectralWindows.end())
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
  if (channelSet.size() < _settings.channelsOut) {
    std::ostringstream str;
    str << "Parameter '-channels-out' was set to an invalid value: " << _settings.channelsOut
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

  // for(size_t interval=0; interval!=_settings.intervalsOut; ++interval)
  //{
  for (size_t outChannelIndex = 0; outChannelIndex != _settings.channelsOut; ++outChannelIndex) {
    makeImagingTableEntry(inputChannelFrequencies, outputIntervalIndex, outChannelIndex,
                          templateEntry);
    templateEntry.outputChannelIndex = outChannelIndex;

    if (_settings.joinedFrequencyDeconvolution) {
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
  if (_settings.endChannel != 0) {
    if (_settings.endChannel > channels.size())
      throw std::runtime_error("Bad channel selection -- more channels selected than available");
    startCh = _settings.startChannel;
    endCh = _settings.endChannel;
  } else {
    startCh = 0;
    endCh = channels.size();
  }
  std::vector<aocommon::ChannelInfo> groupChannels(channels.begin() + startCh,
                                                   channels.begin() + endCh);

  if (_settings.divideChannelFrequencies.empty()) {
    makeImagingTableEntryChannelSettings(groupChannels, outIntervalIndex, outChannelIndex,
                                         _settings.channelsOut, entry);
  } else {
    // We need to separately divide the channels into groups as specified and
    // call the freq division for the group corresponding with the
    // outChannelIndex.
    const size_t nSplits = _settings.divideChannelFrequencies.size();
    for (size_t i = 0; i != nSplits + 1; ++i) {
      const size_t outChannelStart = _settings.channelsOut * i / (nSplits + 1);
      const size_t outChannelEnd = _settings.channelsOut * (i + 1) / (nSplits + 1);
      if (outChannelIndex >= outChannelStart && outChannelIndex < outChannelEnd) {
        double splitFreqLow = (i == 0) ? 0.0 : _settings.divideChannelFrequencies[i - 1];
        double splitFreqHigh = (i == nSplits) ? std::numeric_limits<double>::max()
                                              : _settings.divideChannelFrequencies[i];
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

  if (_settings.spectralCorrection.empty())
    entry.siCorrection = 1.0;
  else {
    double bandwidthCentre = 0.5 * (channels.front().Frequency() + channels.back().Frequency());
    double chCentralFrequency = 0.5 * (entry.lowestFrequency + entry.highestFrequency);
    double chFlux = schaapcommon::fitters::NonLinearPowerLawFitter::Evaluate(
        chCentralFrequency, _settings.spectralCorrection, _settings.spectralCorrectionFrequency);
    double midFlux = schaapcommon::fitters::NonLinearPowerLawFitter::Evaluate(
        bandwidthCentre, _settings.spectralCorrection, _settings.spectralCorrectionFrequency);
    entry.siCorrection = midFlux / chFlux;
    if (outChannelIndex == 0)
      Logger::Debug << "SI correction for first channel: " << entry.siCorrection << '\n';
    if (outChannelIndex + 1 == _settings.channelsOut)
      Logger::Debug << "SI correction for last channel: " << entry.siCorrection << '\n';
  }

  entry.part_index_per_ms.resize(in_memory_data_.empty() ? _settings.filenames.size()
                                                         : in_memory_data_.size());
}

void WSClean::makeImagingTableEntryChannelSettings(
    const std::vector<aocommon::ChannelInfo>& channels, size_t outIntervalIndex,
    size_t outChannelIndex, size_t nOutChannels, ImagingTableEntry& entry) {
  size_t chLowIndex, chHighIndex;
  if (_settings.divideChannelsByGaps) {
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
                               std::to_string(_settings.channelsOut) +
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
  for (PolarizationEnum p : _settings.polarizations) {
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

    if (!_settings.joinedPolarizationDeconvolution) {
      ++templateEntry.joinedGroupIndex;
      ++templateEntry.squaredDeconvolutionIndex;
    }
  }

  if (_settings.joinedPolarizationDeconvolution) {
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
  assert(!_settings.selectedFacets.empty());

  std::map<std::string, size_t> facet_name_and_index;
  for (size_t i = 0; i != facets.size(); ++i) {
    const std::string facet_name = boost::to_lower_copy(facets[i]->DirectionLabel());
    facet_name_and_index.emplace(facet_name, i);
  }

  std::set<size_t> selected_facet_indices;
  for (const std::string& selected_facet : _settings.selectedFacets) {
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
        entry.facet->GetUntrimmedBoundingBox().Centre().x - _settings.trimmedImageWidth / 2;
    entry.centreShiftY =
        entry.facet->GetUntrimmedBoundingBox().Centre().y - _settings.trimmedImageHeight / 2;
  }
}

WSCFitsWriter WSClean::createWSCFitsWriter(const ImagingTableEntry& entry,
                                           const OutputChannelInfo& channel_info, bool isImaginary,
                                           bool isModel) const {
  return WSCFitsWriter(entry, isImaginary, _settings, _deconvolution, _observationInfo, _l_shift,
                       _m_shift, _majorIterationNr, _settings.CommandLine(), channel_info, isModel,
                       _lastStartTime);
}

WSCFitsWriter WSClean::createWSCFitsWriter(const ImagingTableEntry& entry, bool isImaginary,
                                           bool isModel) const {
  return WSCFitsWriter(entry, isImaginary, _settings, _deconvolution, _observationInfo, _l_shift,
                       _m_shift, _majorIterationNr, _settings.CommandLine(),
                       _infoPerChannel[entry.outputChannelIndex], isModel, _lastStartTime);
}

WSCFitsWriter WSClean::createWSCFitsWriter(const ImagingTableEntry& entry,
                                           PolarizationEnum polarization, bool isImaginary,
                                           bool isModel) const {
  return WSCFitsWriter(entry, polarization, isImaginary, _settings, _deconvolution,
                       _observationInfo, _l_shift, _m_shift, _majorIterationNr,
                       _settings.CommandLine(), _infoPerChannel[entry.outputChannelIndex], isModel,
                       _lastStartTime);
}

}  // namespace wsclean
