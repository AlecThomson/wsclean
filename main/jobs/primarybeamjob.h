#ifndef MAIN_JOBS_PRIMARY_BEAM_JOB_H_
#define MAIN_JOBS_PRIMARY_BEAM_JOB_H_

#include <memory>
#include <string>

#include "../../io/imageweightcache.h"
#include "../../scheduling/localjob.h"
#include "../../structures/imagingtable.h"
#include "../../structures/observationinfo.h"
#include "../../structures/primarybeam.h"
#include "../mshelper.h"
#include "../settings.h"

namespace wsclean {

/**
 * Makes the primary beam images of the output channels, which are used to
 * correct the images for the primary beam, the facet beam or the facet
 * solutions. Beam images that already exist on disk are reused when possible.
 */
class PrimaryBeamJob final : public LocalJob {
 public:
  struct Result final : public LocalJobResult {
    // The primary beam that was made last, for correcting the images. Null
    // if no primary beam was made.
    std::unique_ptr<PrimaryBeam> primary_beam;
  };

  /**
   * @param facet_groups The groups of which the beam images are made. Beam
   * images are made only for the last polarization.
   */
  PrimaryBeamJob(ImagingTable::Groups facet_groups, MsHelper& ms_helper,
                 ImageWeightCache& weight_cache, const ObservationInfo& observation_info,
                 double l_shift, double m_shift)
      : facet_groups_(std::move(facet_groups)),
        ms_helper_(&ms_helper),
        weight_cache_(&weight_cache),
        observation_info_(observation_info),
        l_shift_(l_shift),
        m_shift_(m_shift) {}

  // False if the settings don't require a primary beam.
  static bool IsNeeded(const Settings& settings);

  std::unique_ptr<JobResult> Run(JobContext& context) override;

  std::string Description() const override { return "primary beam job"; }

 private:
  ImagingTable::Groups facet_groups_;
  MsHelper* ms_helper_;
  ImageWeightCache* weight_cache_;
  ObservationInfo observation_info_;
  double l_shift_;
  double m_shift_;
};

}  // namespace wsclean

#endif
