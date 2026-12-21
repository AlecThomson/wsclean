#include "griddingjob.h"

#include <limits>
#include <stdexcept>

#include "../idg/averagebeam.h"

#include <aocommon/io/serialostream.h>
#include <aocommon/io/serialistream.h>
#include <schaapcommon/facets/facet.h>

namespace wsclean {

std::unique_ptr<JobResult> GriddingJob::Run(JobContext&) {
  throw std::runtime_error("Gridding jobs are run by the schedulers, not by GriddingJob::Run()");
}

void GriddingJob::Serialize(aocommon::SerialOStream& stream) const {
  stream.UInt32(operation)
      .Bool(image_psf)
      .Bool(subtractModel)
      .UInt32(static_cast<uint32_t>(polarization))
      .Bool(is_first_job)
      .Bool(storeImagingWeights)
      .Ptr(imageWeights)
      .Object(observationInfo)
      .ObjectVector(facets)
      .UInt64(facetGroupIndex)
      .UInt32(major_iteration)
      .Double(user_l_shift)
      .Double(user_m_shift)
      .Double(spectral_index_correction)
      .Double(band_start_frequency)
      .Double(band_end_frequency)
      .Bool(update_beam_info)
      .Bool(is_first_inversion)
      .UInt64(output_interval_index)
      .UInt64(output_channel_index)
      .UInt64(image_count)
      .Object(output_channel_info);

  // msList
  stream.UInt64(msList.size());
  for (const MsListItem& item : msList) item.Serialize(stream);
}

void GriddingJob::Unserialize(aocommon::SerialIStream& stream) {
  operation = static_cast<Operation>(stream.UInt32());
  stream.Bool(image_psf).Bool(subtractModel);
  polarization = static_cast<aocommon::Polarization>(stream.UInt32());
  stream.Bool(is_first_job)
      .Bool(storeImagingWeights)
      .Ptr(imageWeights)
      .Object(observationInfo)
      .ObjectVector(facets)
      .UInt64(facetGroupIndex)
      .UInt32(major_iteration)
      .Double(user_l_shift)
      .Double(user_m_shift)
      .Double(spectral_index_correction)
      .Double(band_start_frequency)
      .Double(band_end_frequency)
      .Bool(update_beam_info)
      .Bool(is_first_inversion)
      .UInt64(output_interval_index)
      .UInt64(output_channel_index)
      .UInt64(image_count)
      .Object(output_channel_info);

  assert(!facets.empty());

  // msList
  msList.resize(stream.UInt64());
  for (MsListItem& item : msList) item.Unserialize(stream);
}

GriddingJob::FacetData::FacetData(size_t _index, double _l_shift, double _m_shift,
                                  std::unique_ptr<MetaDataCache> _cache,
                                  std::unique_ptr<AverageBeam> _average_beam,
                                  const std::shared_ptr<schaapcommon::facets::Facet>& _facet,
                                  std::vector<aocommon::Image>&& _model_images)
    : index{_index},
      l_shift{_l_shift},
      m_shift{_m_shift},
      cache{std::move(_cache)},
      averageBeam{std::move(_average_beam)},
      facet{_facet},
      modelImages{std::move(_model_images)} {}

void GriddingJob::FacetData::Serialize(aocommon::SerialOStream& stream) const {
  stream.ObjectVector(modelImages)
      .UInt64(index)
      .Double(l_shift)
      .Double(m_shift)
      .Ptr(cache)
      .Ptr(averageBeam)
      .Ptr(facet);
}

void GriddingJob::FacetData::Unserialize(aocommon::SerialIStream& stream) {
  stream.ObjectVector(modelImages)
      .UInt64(index)
      .Double(l_shift)
      .Double(m_shift)
      .Ptr(cache)
      .Ptr(averageBeam)
      .Ptr(facet);
}

}  // namespace wsclean
