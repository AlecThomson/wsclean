#ifndef MAIN_JOBS_FACET_STITCH_JOB_H_
#define MAIN_JOBS_FACET_STITCH_JOB_H_

#include <cstddef>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include <schaapcommon/facets/facet.h>
#include <schaapcommon/facets/facetimage.h>

#include "../../io/cachedimageset.h"
#include "../../io/wscfitswriter.h"
#include "../../scheduling/localjob.h"
#include "../../structures/imagingtable.h"
#include "../../structures/outputchannelinfo.h"
#include "../stitchingmemory.h"

namespace wsclean {

/**
 * Create the feathered mask of a facet: the mask of the facet convolved with a
 * tophat kernel of the given radius.
 *
 * The convolution is performed with FFTs, which leaves rounding noise of either
 * sign in the mask. That noise is removed, because the masks of the facets are
 * summed to normalize the stitched image, and noise of opposite signs can
 * cancel out the real coverage of a pixel. See
 * @ref wsclean::tophat_convolution::RemoveMaskNoise().
 *
 * @param facet_image The facet image. The facet must have been set with
 *        SetFacet() before calling this function.
 * @param facet The facet to create the mask for.
 * @param feather_size The radius of the tophat kernel in pixels.
 * @return The feathered mask, with the size of the facet's trimmed bounding
 *         box.
 */
aocommon::Image CreateFeatheredFacetMask(const schaapcommon::facets::FacetImage& facet_image,
                                         const schaapcommon::facets::Facet& facet,
                                         size_t feather_size);

/**
 * Stitches the facet images of an image cache into full images, and stores
 * these in the same cache. Depending on the type of image, the full images are
 * also corrected for the facet beam, written to disk or, for PSFs, fitted.
 */
class FacetStitchJob final : public LocalJob {
 public:
  struct Result final : public LocalJobResult {
    // The facet index of the PSF of which the fit was stored as the central
    // PSF fit, if any; see ProcessFullPsf(). Only set for PSFs.
    std::optional<size_t> central_psf_index;
  };

  /**
   * @param table The entries of the facets to stitch.
   * @param image_cache Holds the facet images, and receives the full images.
   * @param info_per_channel Provides the facet corrections. For PSFs, it
   * receives the fitted beams.
   */
  FacetStitchJob(ImagingTable table, CachedImageSet& image_cache, StitchImageType type,
                 std::vector<OutputChannelInfo>& info_per_channel,
                 WSCFitsWriterFactory writer_factory)
      : table_(std::move(table)),
        image_cache_(&image_cache),
        type_(type),
        info_per_channel_(&info_per_channel),
        writer_factory_(std::move(writer_factory)) {}

  std::unique_ptr<JobResult> Run(JobContext& context) override;

  std::string Description() const override { return "facet stitch job"; }

 private:
  ImagingTable table_;
  CachedImageSet* image_cache_;
  StitchImageType type_;
  std::vector<OutputChannelInfo>* info_per_channel_;
  WSCFitsWriterFactory writer_factory_;
};

}  // namespace wsclean

#endif
