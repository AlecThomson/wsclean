#ifndef MAIN_JOBS_RESTORE_IMAGES_JOB_H_
#define MAIN_JOBS_RESTORE_IMAGES_JOB_H_

#include <memory>
#include <string>
#include <vector>

#include "../../io/wscfitswriter.h"
#include "../../scheduling/localjob.h"
#include "../../structures/imagingtable.h"
#include "../../structures/outputchannelinfo.h"

namespace wsclean {

class CachedImageSet;
class PrimaryBeam;

/**
 * Writes the final images of a run: restores the model images onto the
 * residual images and writes the residual, restored and, if a beam is used,
 * primary-beam corrected images.
 */
class RestoreImagesJob final : public LocalJob {
 public:
  using Result = EmptyJobResult;

  /**
   * @param facet_groups The full images to restore: the first entry of each
   * group is used. Primary-beam corrections are made when the group of the
   * last polarization is restored, so the groups must be ordered by
   * polarization, as ImagingTable::FacetGroups() orders them.
   * @param primary_beam Used to correct the images for the primary beam, the
   * facet beam or the facet solutions. May be null if neither is used.
   */
  RestoreImagesJob(ImagingTable::Groups facet_groups, const CachedImageSet& residual_images,
                   const CachedImageSet& model_images,
                   const std::vector<OutputChannelInfo>& info_per_channel,
                   PrimaryBeam* primary_beam, WSCFitsWriterFactory writer_factory)
      : facet_groups_(std::move(facet_groups)),
        residual_images_(&residual_images),
        model_images_(&model_images),
        info_per_channel_(&info_per_channel),
        primary_beam_(primary_beam),
        writer_factory_(std::move(writer_factory)) {}

  std::unique_ptr<JobResult> Run(JobContext& context) override;

  std::string Description() const override { return "restore images job"; }

 private:
  void RestoreGroup(const Settings& settings, const ImagingTable::Group& group);

  ImagingTable::Groups facet_groups_;
  const CachedImageSet* residual_images_;
  const CachedImageSet* model_images_;
  const std::vector<OutputChannelInfo>* info_per_channel_;
  PrimaryBeam* primary_beam_;
  WSCFitsWriterFactory writer_factory_;
};

}  // namespace wsclean

#endif
