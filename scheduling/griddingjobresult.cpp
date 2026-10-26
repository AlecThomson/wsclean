#include "griddingjobresult.h"

#include <aocommon/io/serialostream.h>
#include <aocommon/io/serialistream.h>

#include "../idg/averagebeam.h"

namespace wsclean {

GriddingJobResult::GriddingJobResult(GriddingJobResult&& source) noexcept = default;
GriddingJobResult::~GriddingJobResult() = default;
GriddingJobResult& GriddingJobResult::operator=(GriddingJobResult&& rhs) noexcept = default;

void GriddingJobResult::Serialize(aocommon::SerialOStream& stream) const {
  stream.UInt32(unique_id)
      .Double(startTime)
      .ObjectVector(facets)
      .Object(channel_info)
      .Bool(overrides_beam_info);
}

void GriddingJobResult::Unserialize(aocommon::SerialIStream& stream) {
  stream.UInt32(unique_id)
      .Double(startTime)
      .ObjectVector(facets)
      .Object(channel_info)
      .Bool(overrides_beam_info);
}

void GriddingJobResult::FacetData::Serialize(aocommon::SerialOStream& stream) const {
  stream.Ptr(cache).Ptr(averageBeam).Double(imageWeight).Double(normalizationFactor);
}

void GriddingJobResult::FacetData::Unserialize(aocommon::SerialIStream& stream) {
  stream.Ptr(cache).Ptr(averageBeam).Double(imageWeight).Double(normalizationFactor);
}

}  // namespace wsclean
