#ifndef WSCLEAN_H
#define WSCLEAN_H

#include <cstdint>
#include <optional>
#include <set>

#include <aocommon/image.h>
#include <aocommon/fits/fitsreader.h>
#include <aocommon/fits/fitswriter.h>
#include <aocommon/multibanddata.h>
#include <aocommon/polarization.h>

#include <schaapcommon/facets/facet.h>

#include <radler/radler.h>

#include "../scheduling/griddingresult.h"
#include "../scheduling/griddingtaskfactory.h"

#include "../io/cachedimageset.h"
#include "../io/wscfitswriter.h"

#include "../structures/imagingtable.h"
#include "../structures/msselection.h"
#include "../structures/observationinfo.h"
#include "../structures/outputchannelinfo.h"
#include "../structures/weightmode.h"

#include "../gridding/msgridder.h"

#include "../msproviders/reorderedmsprovider.h"

#include "stitchingmemory.h"
#include "mshelper.h"
#include "stopwatch.h"
#include "settings.h"

namespace schaapcommon::facets {
class FacetImage;
}  // namespace schaapcommon::facets

namespace wsclean {

class ImageWeightCache;
class PrimaryBeam;

class WSClean {
 public:
  WSClean();
  ~WSClean();

  Settings& GetSettings() { return _settings; }
  const Settings& GetSettings() const { return _settings; }

  // Only for unit tests, this is not used in normal WSClean operation.
  void ResetSettings() { _settings = Settings(); }

  void RunClean();

  /**
   * Entry point for performing a single prediction for an existing model image.
   *
   * In case of a facet-based prediction, the provided model images are assumed
   * to have the same size, so that the image size of the full image can be
   * inferred from the first entry in the _imagingTable in an early stage.
   */
  void RunPredict();

  /**
   * Sets the image size and pixel scale from the first model image, if they were not provided on
   * the command line.
   */
  void InitializePredictImageSettings();

  /**
   * @brief Create a FITS image based on a skymodel.
   */
  void DrawModel();

  void SetInMemoryData(std::vector<std::unique_ptr<InMemoryMs>>&& in_memory_data) {
    in_memory_data_ = std::move(in_memory_data);
  }

 private:
  void runIndependentGroup(ImagingTable& groupTable, std::unique_ptr<PrimaryBeam>& primaryBeam);
  void saveRestoredImagesForGroup(const ImagingTable::Group& group,
                                  std::unique_ptr<PrimaryBeam>& primaryBeam) const;
  void predictGroup(const ImagingTable& groupTable);

  void runFirstInversions(ImagingTable& groupTable, std::unique_ptr<PrimaryBeam>& primaryBeam);
  /**
   * @brief Run first inversion on all entries within a group.
   * @details A group should contain all facets of a single image.
   */
  void runFirstInversionGroup(ImagingTable::Group& facetGroup,
                              std::unique_ptr<PrimaryBeam>& primaryBeam);
  void runMajorIterations(ImagingTable& groupTable, std::unique_ptr<PrimaryBeam>& primaryBeam);

  /**
   * Returns true when gridding is done with a-terms. This can either
   * be enabled by setting the gridWithBeam setting to true or by providing
   * an aterm config file. */
  bool griddingUsesATerms() const {
    return _settings.gridWithBeam || !_settings.atermConfigFilename.empty();
  }

  /**
   * True when the imaging uses any of the methods to apply a beam.
   * A beam can be applied through facetting (with solutions or beam),
   * through gridding with the beam using IDG or by correcting for the beam
   * in image space after imaging.
   */
  bool usesBeam() const {
    return _settings.applyPrimaryBeam || _settings.applyFacetBeam ||
           !_settings.facetSolutionFiles.empty() || griddingUsesATerms();
  }

  std::string PredictModelFileSuffix() const {
    return _settings.applyFacetBeam
               ? "-model-fpb.fits"
               : ((_settings.UseFacetCorrections() || griddingUsesATerms()) ? "-model-pb.fits"
                                                                            : "-model.fits");
  }

  ObservationInfo getObservationInfo() const;
  std::pair<double, double> getLMShift() const;

  void ResetModelColumnsIfUsingFacets(const ImagingTable::Groups& facet_groups);
  void resetModelColumns(const ImagingTableEntry& entry);
  MSSelection selectInterval(MSSelection& fullSelection, size_t intervalIndex);

  void makeImagingTable(size_t outputIntervalIndex);
  void makeImagingTableEntry(const std::vector<aocommon::ChannelInfo>& channels,
                             size_t outIntervalIndex, size_t outChannelIndex,
                             ImagingTableEntry& entry);
  void makeImagingTableEntryChannelSettings(const std::vector<aocommon::ChannelInfo>& channels,
                                            size_t outIntervalIndex, size_t outChannelIndex,
                                            size_t nOutChannels, ImagingTableEntry& entry);
  void addPolarizationsToImagingTable(ImagingTableEntry& templateEntry);
  void addFacetsToImagingTable(ImagingTableEntry& templateEntry, const size_t facet_count);
  void updateFacetsInImagingTable(
      const std::vector<std::shared_ptr<schaapcommon::facets::Facet>>& facets, bool updateDdPsfs);
  void applyFacetSelection(const std::vector<std::shared_ptr<schaapcommon::facets::Facet>>& facets);
  std::unique_ptr<ImageWeightCache> createWeightCache();

  /**
   * Initializes full-size model images for the given entry. Depending on the
   * settings, this might load existing images from disk or initialize
   * them to zero.
   */
  void initializeModelImages(size_t facet_group_size, const ImagingTableEntry& entry,
                             aocommon::PolarizationEnum polarization, size_t maxFacetGroupIndex);
  void readExistingModelImages(size_t facet_group_size, const ImagingTableEntry& entry,
                               aocommon::PolarizationEnum polarization, size_t maxFacetGroupIndex);
  /**
   * Override the image settings given a FitsReader object.
   * The boolean return value indicates whether the gridder needs
   * to be reset.
   */
  bool overrideImageSettings(const aocommon::FitsReader& reader);
  void loadExistingImage(size_t facet_group_size, ImagingTableEntry& entry, bool isPSF);

  void ImagePsf(ImagingTable::Group&& facet_group);
  void ImagePsfCallback(ImagingTable::Group facet_group, GriddingResult& result);

  void ImageMain(ImagingTable::Group& facet_group, bool is_first_inversion, bool update_beam_info);
  void ImageMainCallback(ImagingTable::Group facet_group, GriddingResult& result,
                         bool is_first_inversion);

  void Predict(const ImagingTable::Group& facet_group);

  void saveUVImage(const aocommon::Image& image, const ImagingTableEntry& entry, bool isImaginary,
                   const std::string& prefix) const;

  // Normalizes and fits a full size PSF and writes it, see ProcessFullPsf().
  void processFullPSF(aocommon::Image& image, const ImagingTableEntry& entry);

  // Merges the channel info in a gridding result into the central channel info
  // (_infoPerChannel).
  void MergeChannelInfo(const ImagingTable::Group& facet_group, const GriddingResult& result);

  /**
   * @brief Stitch facets for all FacetGroups
   */
  void stitchFacets(const ImagingTable& table, CachedImageSet& image_cache, StitchImageType type);
  /**
   * Partition model image into facets and save them into fits files
   */
  void partitionModelIntoFacets(const ImagingTable::Groups& facetGroups, bool isPredictOnly);

  /**
   * Partition image into facets for a single (Facet)Group
   */
  void partitionSingleGroup(const ImagingTable::Group& facetGroup, size_t imageIndex,
                            CachedImageSet& imageCache, const aocommon::Image& fullImage,
                            schaapcommon::facets::FacetImage& facetImage, bool isPredictOnly);

  void writeFirstResidualImages(const ImagingTable& groupTable) const;
  void WriteModelImages(const ImagingTable::Groups& facet_groups) const;

  double minTheoreticalBeamSize(const ImagingTable& table) const;

  void makeBeam();

  WSCFitsWriter createWSCFitsWriter(const ImagingTableEntry& entry,
                                    const OutputChannelInfo& channel_info, bool isImaginary,
                                    bool isModel) const;

  WSCFitsWriter createWSCFitsWriter(const ImagingTableEntry& entry, bool isImaginary,
                                    bool isModel) const;

  WSCFitsWriter createWSCFitsWriter(const ImagingTableEntry& entry,
                                    aocommon::PolarizationEnum polarization, bool isImaginary,
                                    bool isModel) const;
  /**
   * @brief Apply the H5 solution to the (restored) image and save as -pb.fits
   * file. Method is only invoked in case no beam corrections are applied.
   */
  void correctImagesH5(aocommon::FitsWriter& writer, const ImagingTable::Group& group,
                       const ImageFilename& imageName, const std::string& filenameKind) const;

  void storeAverageBeam(const ImagingTableEntry& entry, std::unique_ptr<AverageBeam>& averageBeam);

  /**
   * @brief Compute the total amount of MSProviders that will be generated.
   * This number is needed to initialize the writer locks in the prediction
   * tasks, which are set via a call to task_manager_->Start(). The
   * number of @p MSProviders is the acummulated number of bands per MS.
   *
   * @return size_t Number of MSProviders
   */
  size_t getMaxNrMSProviders() const {
    size_t msCount = 0;
    for (const auto& msBand : _msBands) msCount += msBand.HighestDataDescId() + 1;
    return msCount;
  }

  MSSelection _globalSelection;
  std::vector<std::unique_ptr<InMemoryMs>> in_memory_data_;

  Settings _settings;

  std::vector<OutputChannelInfo> _infoPerChannel;
  OutputChannelInfo _infoForMFS;
  mutable std::mutex _infoForMFSMutex;

  std::unique_ptr<MsHelper> _msHelper;
  std::unique_ptr<GriddingTaskFactory> _griddingTaskFactory;
  std::unique_ptr<GriddingTaskManager> task_manager_;
  std::unique_ptr<ImageWeightCache> _imageWeightCache;
  Stopwatch _inversionWatch, _predictingWatch, _deconvolutionWatch;
  bool _isFirstInversionTask;  // Becomes false after the first inversion task.
  size_t _majorIterationNr;
  // The PSF and residual caches are owned by the task manager (see
  // GriddingTaskManager::GetImageCache) and valid while task_manager_ exists.
  CachedImageSet* psf_images_ = nullptr;
  CachedImageSet _modelImages;
  CachedImageSet* residual_images_ = nullptr;
  CachedImageSet _scalarBeamImages;
  CachedImageSet _matrixBeamImages;
  std::vector<aocommon::MultiBandData> _msBands;
  // Radler object only needed in RunClean runs.
  std::optional<radler::Radler> _deconvolution;
  ImagingTable _imagingTable;
  ObservationInfo _observationInfo;
  std::size_t _facetCount;  // 0 means facets are not used.
  std::size_t _ddPsfCount;  // 0 means dd-psfs are not used.
  /// These contain the user-requested image shift values converted from ra,dec
  /// to l,m units
  /// @{
  double _l_shift;
  double _m_shift;
  /// @}

  // Start time reported by the last gridding result. It is the date in the
  // fits headers of the images that WSClean writes itself.
  double _lastStartTime;
};

}  // namespace wsclean

#endif
