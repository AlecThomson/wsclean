#ifndef MAIN_JOBS_PRIMARY_BEAM_JOB_H_
#define MAIN_JOBS_PRIMARY_BEAM_JOB_H_

#include <memory>
#include <string>
#include <vector>

#include "../../io/imageweightcache.h"
#include "../../scheduling/job.h"
#include "../../structures/imagingtable.h"
#include "../../structures/imagingtableentry.h"
#include "../../structures/imageweights.h"
#include "../../structures/mslistitem.h"
#include "../../structures/observationinfo.h"
#include "../mshelper.h"
#include "../settings.h"

namespace wsclean {

// Empty result. PrimaryBeamJob writes the beam images to disk.
class PrimaryBeamJobResult final : public JobResult {
 public:
  void Serialize(aocommon::SerialOStream& stream) const override {}
  void Unserialize(aocommon::SerialIStream& stream) override {}
};

/**
 * Makes the primary beam images of one output channel, which are used to
 * correct the images for the primary beam, the facet beam or the facet
 * solutions. Beam images that already exist on disk are reused when possible.
 * The images are corrected later with the beam images on disk, see
 * PrimaryBeam::CorrectImages().
 *
 * It holds copies of everything it needs, so that it can run on the node that
 * grids its channel. With node local temporary directories, that node holds the
 * only copy of the reordered data of the channel.
 */
class PrimaryBeamJob final : public DistributableJob {
 public:
  using Result = PrimaryBeamJobResult;

  PrimaryBeamJob() = default;
  PrimaryBeamJob(JobDistribution distribution, const ImagingTableEntry& entry,
                 std::vector<MsListItem> ms_list, std::shared_ptr<ImageWeights> weights,
                 const ObservationInfo& observation_info, double l_shift, double m_shift)
      : DistributableJob(distribution),
        entry_(entry),
        ms_list_(std::move(ms_list)),
        weights_(std::move(weights)),
        observation_info_(observation_info),
        l_shift_(l_shift),
        m_shift_(m_shift) {}

  // False if the settings don't require a primary beam.
  static bool IsNeeded(const Settings& settings);

  /**
   * Makes a job for each output channel of the facet groups. The beam images
   * of a channel are made for its entry of the last polarization and the first
   * facet, on the node that handles the channel.
   */
  static std::vector<PrimaryBeamJob> Make(const Settings& settings,
                                          const ImagingTable::Groups& facet_groups,
                                          MsHelper& ms_helper, ImageWeightCache& weight_cache,
                                          const ObservationInfo& observation_info, double l_shift,
                                          double m_shift);

  std::unique_ptr<JobResult> Run(JobContext& context) override;

  std::string Description() const override { return "primary beam"; }

  void Serialize(aocommon::SerialOStream& stream) const override;
  void Unserialize(aocommon::SerialIStream& stream) override;

 private:
  template <typename Self, typename Stream>
  static void SerializeImpl(Self&& self, Stream& stream);

  ImagingTableEntry entry_;
  // The measurement sets and weights are only set when a beam is made, not
  // for a unitary beam.
  std::vector<MsListItem> ms_list_;
  std::shared_ptr<ImageWeights> weights_;
  ObservationInfo observation_info_;
  double l_shift_ = 0.0;
  double m_shift_ = 0.0;
};

}  // namespace wsclean

#endif
