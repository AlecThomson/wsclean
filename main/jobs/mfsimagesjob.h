#ifndef MAIN_JOBS_MFS_IMAGES_JOB_H_
#define MAIN_JOBS_MFS_IMAGES_JOB_H_

#include <cstddef>
#include <memory>
#include <string>
#include <vector>

#include "../../scheduling/localjob.h"
#include "../../structures/outputchannelinfo.h"

namespace wsclean {

/**
 * Makes the multi-frequency synthesis (MFS) images of an interval by
 * combining the images of the output channels, which are read from disk.
 * Images that belong together are made by one task, and the tasks run in
 * parallel on the thread pool.
 */
class MfsImagesJob final : public LocalJob {
 public:
  struct Result final : public LocalJobResult {
    /// The info for the MFS images, with the beam fitted to the MFS PSF.
    OutputChannelInfo info_for_mfs;
  };

  /**
   * @param info_for_mfs The info of the MFS images so far, e.g. the index of
   * the central PSF.
   * @param dd_psf_count The number of direction-dependent PSFs, or zero if
   * these are not used.
   */
  MfsImagesJob(size_t interval_index, const std::vector<OutputChannelInfo>& info_per_channel,
               OutputChannelInfo info_for_mfs, size_t dd_psf_count)
      : interval_index_(interval_index),
        info_per_channel_(&info_per_channel),
        info_for_mfs_(std::move(info_for_mfs)),
        dd_psf_count_(dd_psf_count) {}

  std::unique_ptr<JobResult> Run(JobContext& context) override;

  std::string Description() const override { return "mfs images"; }

 private:
  size_t interval_index_;
  const std::vector<OutputChannelInfo>* info_per_channel_;
  OutputChannelInfo info_for_mfs_;
  size_t dd_psf_count_;
};

}  // namespace wsclean

#endif
