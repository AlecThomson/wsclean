#include "griddingresult.h"

#include <aocommon/io/serialostream.h>
#include <aocommon/io/serialistream.h>

#include "../idg/averagebeam.h"

namespace wsclean {

GriddingResult::GriddingResult(GriddingResult&& source) noexcept = default;
GriddingResult::~GriddingResult() = default;
GriddingResult& GriddingResult::operator=(GriddingResult&& rhs) noexcept = default;

void GriddingResult::Serialize(aocommon::SerialOStream& stream) const {
  stream.UInt32(unique_id)
      .Double(startTime)
      .ObjectVector(facets)
      .Object(channel_info)
      .Bool(overrides_beam_info);
}

void GriddingResult::Unserialize(aocommon::SerialIStream& stream) {
  stream.UInt32(unique_id)
      .Double(startTime)
      .ObjectVector(facets)
      .Object(channel_info)
      .Bool(overrides_beam_info);
}

void GriddingResult::FacetData::Serialize(aocommon::SerialOStream& stream) const {
  stream.Ptr(cache).Ptr(averageBeam).Double(imageWeight).Double(normalizationFactor);
}

void GriddingResult::FacetData::Unserialize(aocommon::SerialIStream& stream) {
  stream.Ptr(cache).Ptr(averageBeam).Double(imageWeight).Double(normalizationFactor);
}

}  // namespace wsclean
