#include "griddingjobresult.h"

#include <aocommon/io/serialostream.h>
#include <aocommon/io/serialistream.h>

#include "../idg/averagebeam.h"

namespace wsclean {

GriddingJobResult::GriddingJobResult(GriddingJobResult&& source) noexcept = default;
GriddingJobResult::~GriddingJobResult() = default;
GriddingJobResult& GriddingJobResult::operator=(GriddingJobResult&& rhs) noexcept = default;

template <typename Self, typename Stream>
void GriddingJobResult::SerializeImpl(Self&& self, Stream& stream) {
  stream.Double(self.start_time)
      .ObjectVector(self.facets)
      .Object(self.channel_info)
      .Bool(self.overrides_beam_info);
}

void GriddingJobResult::Serialize(aocommon::SerialOStream& stream) const {
  SerializeImpl(*this, stream);
}

void GriddingJobResult::Unserialize(aocommon::SerialIStream& stream) {
  SerializeImpl(*this, stream);
}

void GriddingJobResult::FacetData::Serialize(aocommon::SerialOStream& stream) const {
  stream.Ptr(cache).Ptr(averageBeam).Double(imageWeight).Double(normalizationFactor);
}

void GriddingJobResult::FacetData::Unserialize(aocommon::SerialIStream& stream) {
  stream.Ptr(cache).Ptr(averageBeam).Double(imageWeight).Double(normalizationFactor);
}

}  // namespace wsclean
