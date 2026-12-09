#ifndef MAIN_JOBS_WRITE_IMAGES_JOB_H_
#define MAIN_JOBS_WRITE_IMAGES_JOB_H_

#include <memory>
#include <string>
#include <vector>

#include "../../io/cachedimageset.h"
#include "../../io/wscfitswriter.h"
#include "../../scheduling/localjob.h"
#include "../../structures/imagingtableentry.h"

namespace wsclean {

/**
 * Writes the full-size images of a cache to FITS files, one per entry.
 */
class WriteImagesJob final : public LocalJob {
 public:
  using Result = EmptyJobResult;

  enum class Kind {
    // The residual images after the first major iteration (-save-first-residual).
    kIterationResidual,
    // The model images.
    kModel
  };

  /**
   * @param entries The entries to write an image for. The facets of a facet
   * group share one image, so one entry per facet group suffices. The entries
   * and the cache must outlive the job.
   */
  WriteImagesJob(Kind kind, std::vector<const ImagingTableEntry*> entries,
                 const CachedImageSet& cache, size_t iteration, WSCFitsWriterFactory writer_factory)
      : kind_(kind),
        entries_(std::move(entries)),
        cache_(&cache),
        iteration_(iteration),
        writer_factory_(std::move(writer_factory)) {}

  std::unique_ptr<JobResult> Run(JobContext& context) override;

  std::string Description() const override;

 private:
  Kind kind_;
  std::vector<const ImagingTableEntry*> entries_;
  const CachedImageSet* cache_;
  size_t iteration_;
  WSCFitsWriterFactory writer_factory_;
};

}  // namespace wsclean

#endif
