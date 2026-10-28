#ifndef MAIN_JOBS_LOAD_EXISTING_IMAGES_JOB_H_
#define MAIN_JOBS_LOAD_EXISTING_IMAGES_JOB_H_

#include <cstddef>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "../../io/cachedimageset.h"
#include "../../io/wscfitswriter.h"
#include "../../scheduling/localjob.h"
#include "../../structures/imagingtableentry.h"
#include "../../structures/outputchannelinfo.h"

namespace wsclean {

/**
 * Reads the PSFs or dirty images of an earlier run from disk (-reuse-psf and
 * -reuse-dirty) instead of imaging them, and stores them in an image cache.
 */
class LoadExistingImagesJob final : public LocalJob {
 public:
  enum class Kind { kPsf, kDirty };

  struct Result final : public LocalJobResult {
    // The facet index of the PSF of which the fit was stored as the central
    // PSF fit, if any; see ProcessFullPsf(). Only set for PSFs.
    std::optional<size_t> central_psf_index;
  };

  /**
   * @param entries The entries to load the image of. Their image weight and
   * normalization factor are updated from the fits file.
   * @param image_cache Receives the images: the PSF or the residual cache.
   * @param info_per_channel Receives the weights and, for PSFs, the fitted
   * beams of the loaded images.
   */
  LoadExistingImagesJob(Kind kind, std::vector<ImagingTableEntry*> entries,
                        CachedImageSet& image_cache,
                        std::vector<OutputChannelInfo>& info_per_channel,
                        WSCFitsWriterFactory writer_factory)
      : kind_(kind),
        entries_(std::move(entries)),
        image_cache_(&image_cache),
        info_per_channel_(&info_per_channel),
        writer_factory_(std::move(writer_factory)) {}

  std::unique_ptr<JobResult> Run(JobContext& context) override;

  std::string Description() const override {
    return kind_ == Kind::kPsf ? "load existing psf job" : "load existing dirty job";
  }

 private:
  Kind kind_;
  std::vector<ImagingTableEntry*> entries_;
  CachedImageSet* image_cache_;
  std::vector<OutputChannelInfo>* info_per_channel_;
  WSCFitsWriterFactory writer_factory_;
};

}  // namespace wsclean

#endif
