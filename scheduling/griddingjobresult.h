#ifndef SCHEDULING_GRIDDING_JOB_RESULT_H_
#define SCHEDULING_GRIDDING_JOB_RESULT_H_

#include <string>

#include <aocommon/image.h>
#include <aocommon/io/serialstreamfwd.h>

#include "../idg/averagebeam.h"
#include "../gridding/averagecorrection.h"
#include "../structures/outputchannelinfo.h"

#include "job.h"
#include "metadatacache.h"

namespace wsclean {

class AverageBeam;

struct GriddingJobResult final : public JobResult {
  GriddingJobResult() = default;
  GriddingJobResult(const GriddingJobResult& source) = delete;
  GriddingJobResult(GriddingJobResult&& source) noexcept;
  ~GriddingJobResult() override;
  GriddingJobResult& operator=(const GriddingJobResult& rhs) = delete;
  GriddingJobResult& operator=(GriddingJobResult&& rhs) noexcept;

  // These values are equal for all facets.
  double start_time = 0.0;

  /// FacetData holds values that differ between facets.
  struct FacetData {
    std::unique_ptr<MetaDataCache> cache;
    std::unique_ptr<AverageBeam> averageBeam;
    // Image weight and normalization factor of the gridder of this facet.
    // The channel info only holds the values of one of the facets.
    double imageWeight = 0.0;
    double normalizationFactor = 1.0;

    void Serialize(aocommon::SerialOStream& stream) const;
    void Unserialize(aocommon::SerialIStream& stream);
  };
  std::vector<FacetData> facets;

  /**
   * The channel info as updated by the gridding call(s) that produced this
   * result. It holds the corrections of the facets that this result covers,
   * and the values that are equal for all facets. Merge it into the central
   * channel info with OutputChannelInfo::Merge().
   */
  OutputChannelInfo channel_info;

  // True when channel_info holds the beam fitting result or beam estimate.
  bool overrides_beam_info = false;

  // Only used to merge the results of multiple RunDirect() calls for
  // different facets of the same job; not serialized.
  bool has_channel_info = false;

  void Serialize(aocommon::SerialOStream& stream) const override;
  void Unserialize(aocommon::SerialIStream& stream) override;

 private:
  template <typename Self, typename Stream>
  static void SerializeImpl(Self&& self, Stream& stream);
};

}  // namespace wsclean

#endif
