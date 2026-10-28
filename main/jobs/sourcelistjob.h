#ifndef MAIN_JOBS_SOURCE_LIST_JOB_H_
#define MAIN_JOBS_SOURCE_LIST_JOB_H_

#include <memory>
#include <string>
#include <vector>

#include "../../scheduling/localjob.h"
#include "../../structures/imagingtable.h"
#include "../../structures/observationinfo.h"
#include "../../structures/outputchannelinfo.h"

namespace radler {
class Radler;
}

namespace wsclean {

class CachedImageSet;

/**
 * Writes the source (component) lists of the deconvolution (-save-source-list),
 * and, if a beam is used, the primary-beam corrected lists.
 */
class SourceListJob final : public LocalJob {
 public:
  using Result = EmptyJobResult;

  /**
   * @param table The deconvolved entries, i.e. without the DD-PSF entries.
   * @param imaging_table The full imaging table, for the facet-beam corrected list.
   */
  SourceListJob(ImagingTable table, const ImagingTable& imaging_table, CachedImageSet& psf_images,
                CachedImageSet& model_images, CachedImageSet& residual_images,
                const radler::Radler& radler,
                const std::vector<OutputChannelInfo>& info_per_channel,
                const ObservationInfo& observation_info, double l_shift, double m_shift)
      : table_(std::move(table)),
        imaging_table_(&imaging_table),
        psf_images_(&psf_images),
        model_images_(&model_images),
        residual_images_(&residual_images),
        radler_(&radler),
        info_per_channel_(&info_per_channel),
        observation_info_(observation_info),
        l_shift_(l_shift),
        m_shift_(m_shift) {}

  std::unique_ptr<JobResult> Run(JobContext& context) override;

  std::string Description() const override { return "source list job"; }

 private:
  ImagingTable table_;
  const ImagingTable* imaging_table_;
  CachedImageSet* psf_images_;
  CachedImageSet* model_images_;
  CachedImageSet* residual_images_;
  const radler::Radler* radler_;
  const std::vector<OutputChannelInfo>* info_per_channel_;
  ObservationInfo observation_info_;
  double l_shift_;
  double m_shift_;
};

}  // namespace wsclean

#endif
