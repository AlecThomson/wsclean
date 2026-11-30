#ifndef WSCLEAN_IO_INVERSION_OUTPUT_PROCESSOR_H_
#define WSCLEAN_IO_INVERSION_OUTPUT_PROCESSOR_H_

#include <cstddef>
#include <vector>

#include <aocommon/image.h>
#include <aocommon/polarization.h>

#include <schaapcommon/facets/facet.h>

#include "cachedimageset.h"
#include "wscfitswriter.h"
#include "../gridding/averagecorrection.h"
#include "../main/settings.h"
#include "../scheduling/griddingjob.h"
#include "../structures/outputchannelinfo.h"

namespace wsclean {

// What a gridder produced for one facet in an inversion.
struct FacetInversionOutput {
  size_t facet_index = 0;
  // Null when facets are not used.
  const schaapcommon::facets::Facet* facet = nullptr;
  /**
   * The produced images. For complex polarizations (XY/YX), images[0] is the
   * real part and images[1] the imaginary part. With IDG and multiple
   * polarizations, it holds all polarizations, in the order of
   * Settings::polarizations. In all other cases it holds a single image.
   */
  std::vector<aocommon::Image> images;
  double image_weight = 0.0;
  double normalization_factor = 1.0;
  size_t w_grid_size = 0;
  double effective_visibility_count = 0.0;
  AverageCorrection average_correction;
  AverageCorrection average_correction_with_smearing;
  AverageCorrection average_beam_correction;
};

// What the gridders of one gridding call produced in an inversion.
struct InversionOutput {
  std::vector<FacetInversionOutput> facets;
  // The values below are equal for all facets.
  double beam_size = 0.0;
  size_t gridded_visibility_count = 0;
  double visibility_weight_sum = 0.0;
  bool is_dd_psf = false;
};

/**
 * Processes and stores the images that the gridders of an inversion job
 * produced: normalizes images, combines XY and YX, writes dirty images,
 * processes PSFs, and stores the images in the image cache of the job. It
 * also updates the channel info with the results.
 *
 * It only deals with images: it has no knowledge of gridders or of how jobs
 * are scheduled.
 */
class InversionOutputProcessor {
 public:
  /**
   * @param image_cache The PSF cache for PSF jobs, otherwise the residual
   * cache, of the job's interval and channel.
   * @param start_time Start time of the gridded data, for the fits headers.
   */
  InversionOutputProcessor(const Settings& settings, const GriddingJob& job,
                           CachedImageSet& image_cache, double start_time)
      : settings_(settings), job_(job), image_cache_(image_cache), start_time_(start_time) {}

  /**
   * @param channel_info Is updated with the results. It is the job's copy of
   * the channel info; the caller merges it into the result.
   * @return True when channel_info holds the beam fitting result (or beam
   * estimate) after processing. See GriddingJobResult::overrides_beam_info.
   */
  bool Process(InversionOutput& output, OutputChannelInfo& channel_info);

 private:
  void ProcessImages(InversionOutput& output, OutputChannelInfo& channel_info);

  // Returns true when channel_info now holds the beam fitting result.
  bool ProcessPsfs(InversionOutput& output, OutputChannelInfo& channel_info);

  // Stores an image. YX images are combined with the XY image, which must
  // have been stored before, and stored as XY.
  void StoreAndCombineXYandYX(size_t facet_index, const schaapcommon::facets::Facet* facet,
                              aocommon::PolarizationEnum polarization, bool is_imaginary,
                              const aocommon::Image& image);

  WSCFitsWriter CreateWriter(const OutputChannelInfo& channel_info,
                             aocommon::PolarizationEnum polarization, bool is_imaginary) const {
    return CreateJobFitsWriter(job_, settings_, channel_info, polarization, is_imaginary, false,
                               start_time_);
  }

  const Settings& settings_;
  const GriddingJob& job_;
  CachedImageSet& image_cache_;
  double start_time_;
};

}  // namespace wsclean

#endif
