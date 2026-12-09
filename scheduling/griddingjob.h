#ifndef SCHEDULING_GRIDDING_JOB_H_
#define SCHEDULING_GRIDDING_JOB_H_

#include <algorithm>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

#include <aocommon/io/serialstreamfwd.h>
#include <aocommon/image.h>
#include <aocommon/polarization.h>

#include "../main/settings.h"
#include "../structures/imageweights.h"
#include "../structures/mslistitem.h"
#include "../structures/observationinfo.h"
#include "../structures/outputchannelinfo.h"

#include "griddingjobresult.h"
#include "job.h"
#include "metadatacache.h"

namespace schaapcommon {
namespace facets {
class Facet;
}
}  // namespace schaapcommon

namespace wsclean {

class AverageBeam;

/**
 * Grids (inverts) or degrids (predicts) the visibilities of a group of facets
 * of one output channel. The schedulers run the facets of a gridding job as
 * separate parts, or all facets at once with shared reads and writes.
 */
class GriddingJob final : public DistributableJob {
 public:
  using Result = GriddingJobResult;

  GriddingJob() = default;
  explicit GriddingJob(JobDistribution distribution) : DistributableJob(distribution) {}
  GriddingJob(const GriddingJob&) = delete;
  GriddingJob(GriddingJob&& source) noexcept = default;
  ~GriddingJob() noexcept override = default;
  GriddingJob& operator=(const GriddingJob& source) = delete;
  GriddingJob& operator=(GriddingJob&& source) noexcept = default;

  /// Throws: the schedulers run gridding jobs through
  /// JobScheduler::RunDirect(), so that they can split or batch the facets.
  std::unique_ptr<JobResult> Run(JobContext& context) override;

  /// "psf", "invert" or "predict".
  std::string Description() const override {
    if (operation == Predict) return "predict";
    return image_psf ? "psf" : "invert";
  }

  enum Operation { Invert, Predict } operation;

  aocommon::PolarizationEnum polarization;

  /// Only used for the FITS headers of the images.
  /// @{
  uint32_t major_iteration = 0;
  double user_l_shift = 0.0;
  double user_m_shift = 0.0;
  double band_start_frequency = 0.0;
  double band_end_frequency = 0.0;
  /// @}

  /// Factor by which the produced images are multiplied, see
  /// ImagingTableEntry::siCorrection.
  double spectral_index_correction = 1.0;

  bool image_psf;      // Only for invert jobs.
  bool subtractModel;  // Only for invert jobs.

  bool is_first_job;
  bool storeImagingWeights;         // Only for invert jobs.
  bool update_beam_info = false;    // Only for invert jobs.
  bool is_first_inversion = false;  // Only for invert jobs.

  std::shared_ptr<ImageWeights> imageWeights;
  std::vector<MsListItem> msList;

  ObservationInfo observationInfo;
  /// Number of images that the job produces: normally one, for XY two (real
  /// and imaginary), and for YX zero, because its images are combined with
  /// those of XY.
  size_t image_count = 0;
  /// Interval and channel index of the job in the imaging table.
  size_t output_interval_index = 0;
  size_t output_channel_index = 0;
  /// Copy of the channel info as it was when the job was created. The result
  /// of a job is returned through GriddingJobResult::channel_info.
  OutputChannelInfo output_channel_info;

  struct FacetData {
    /// The default constructor is required since deserializing an ObjectVector
    /// first creates empty objects and then calls Unserialize on those objects.
    FacetData() = default;

    explicit FacetData(size_t _index, double _l_shift, double _m_shift,
                       std::unique_ptr<MetaDataCache> _cache,
                       std::unique_ptr<AverageBeam> _average_beam,
                       const std::shared_ptr<schaapcommon::facets::Facet>& _facet,
                       std::vector<aocommon::Image>&& _model_images);

    void Serialize(aocommon::SerialOStream& stream) const;
    void Unserialize(aocommon::SerialIStream& stream);

    size_t index;    ///< Index of the facet, between zero and n_facets.
    double l_shift;  ///< l_shift, adjusted to the center of the facet.
    double m_shift;  ///< m_shift, adjusted to the center of the facet.
    std::unique_ptr<MetaDataCache> cache;
    std::unique_ptr<AverageBeam> averageBeam;
    /// The facet itself. If null, faceting is disabled.
    std::shared_ptr<schaapcommon::facets::Facet> facet;

    /// Images for prediction. For complex polarizations (XY/YX) this holds the
    /// real and the imaginary image. With IDG and full polarization imaging
    /// (Polarization::FullStokes) it holds all four images, ordered IQUV. In
    /// all other cases it holds a single image.
    std::vector<aocommon::Image> modelImages;
  };

  /// 'facets' always contains at least one element.
  /// When faceting is disabled, there is always a single element with
  /// a null 'facet' pointer. That 'facet' covers the entire image.
  std::vector<FacetData> facets;
  size_t facetGroupIndex;

  void Serialize(aocommon::SerialOStream& stream) const override;
  void Unserialize(aocommon::SerialIStream& stream) override;

  // Number of parallel gridders that we are allowed to launch, when doing
  // shared reads. NB! This is not necessarilly the same as the global number.
  size_t num_parallel_gridders_ = 1;
};

/**
 * True when a gridding job grids all its facets at once, in one batch: inverts
 * with shared facet reads, predicts with shared facet writes. Otherwise, the
 * facets of a job are gridded separately.
 */
inline bool IsGriddingBatched(const Settings& settings, GriddingJob::Operation operation) {
  switch (operation) {
    case GriddingJob::Invert:
      return settings.shared_facet_reads;
    case GriddingJob::Predict:
      return settings.shared_facet_writes;
  }
  return false;
}

/// The number of gridders that a batched gridding job with n_facets facets
/// runs in parallel.
inline size_t NParallelGridders(const Settings& settings, size_t n_facets) {
  return std::max<size_t>(1, std::min(settings.parallel_gridding, n_facets));
}

/**
 * The number of gridding jobs that a scheduler runs in parallel, for jobs of
 * the given operation with n_facets facets each. Every job uses the
 * resources of one slot. A batched gridding job runs multiple gridders, so
 * fewer, larger slots are used, which the job divides over its gridders.
 */
inline size_t NParallelGriddingJobs(const Settings& settings, GriddingJob::Operation operation,
                                    size_t n_facets) {
  if (!IsGriddingBatched(settings, operation)) return settings.parallel_gridding;
  return std::max<size_t>(1, settings.parallel_gridding / NParallelGridders(settings, n_facets));
}

}  // namespace wsclean

#endif
