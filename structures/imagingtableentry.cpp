#include "imagingtableentry.h"

#include <memory>

#include <aocommon/io/serialistream.h>
#include <aocommon/io/serialostream.h>

#include <radler/work_table_entry.h>
#include <schaapcommon/facets/facet.h>

#include "../io/cachedimageaccessor.h"

namespace wsclean {

ImagingTableEntry::ImagingTableEntry()
    : index(0),
      lowestFrequency(0.0),
      highestFrequency(0.0),
      bandStartFrequency(0.0),
      bandEndFrequency(0.0),
      inputChannelCount(0),
      polarization(aocommon::Polarization::StokesI),
      facetGroupIndex(0),
      facetIndex(0),
      facet(nullptr),
      isDdPsf(false),
      centreShiftX(0),
      centreShiftY(0),
      outputChannelIndex(0),
      outputIntervalIndex(0),
      part_index_per_ms(),
      squaredDeconvolutionIndex(0),
      joinedGroupIndex(0),
      imageCount(0),
      tmpFilePrefix(),
      imageWeight(0.0) {}

std::unique_ptr<radler::WorkTableEntry> ImagingTableEntry::CreateDeconvolutionEntry(
    size_t channel_index_offset, CachedImageSet* psf_images, CachedImageSet& model_images,
    CachedImageSet& residual_images,
    const std::vector<std::shared_ptr<schaapcommon::facets::Facet>>& psf_facets,
    bool is_imaginary) const {
  auto entry = std::make_unique<radler::WorkTableEntry>();

  entry->index = index;
  entry->band_start_frequency = bandStartFrequency;
  entry->band_end_frequency = bandEndFrequency;
  entry->polarization = polarization;
  entry->mask_channel_index = outputChannelIndex;
  entry->original_channel_index = outputChannelIndex - channel_index_offset;
  entry->original_interval_index = outputIntervalIndex;
  entry->image_weight = imageWeight;

  // A PSF accessor is only needed for the first entry of a squared group.
  if (psf_images) {
    if (psf_facets.empty()) {
      entry->psf_accessors.emplace_back(std::make_unique<CachedImageAccessor>(
          *psf_images, polarization, outputChannelIndex, is_imaginary));
    } else {
      for (size_t facet_id = 0; facet_id < psf_facets.size(); ++facet_id) {
        entry->psf_accessors.emplace_back(
            std::make_unique<CachedImageAccessor>(*psf_images, polarization, outputChannelIndex,
                                                  facet_id, psf_facets[facet_id], is_imaginary));
      }
    }
  }
  entry->model_accessor = std::make_unique<CachedImageAccessor>(model_images, polarization,
                                                                outputChannelIndex, is_imaginary);
  entry->residual_accessor = std::make_unique<CachedImageAccessor>(
      residual_images, polarization, outputChannelIndex, is_imaginary);

  return entry;
}

template <typename Self, typename Stream>
void ImagingTableEntry::SerializeImpl(Self&& self, Stream& stream) {
  stream.UInt64(self.index)
      .Double(self.lowestFrequency)
      .Double(self.highestFrequency)
      .Double(self.bandStartFrequency)
      .Double(self.bandEndFrequency)
      .Double(self.siCorrection)
      .UInt64(self.inputChannelCount)
      .EnumUInt32(self.polarization)
      .UInt64(self.facetGroupIndex)
      .UInt64(self.facetIndex)
      .Ptr(self.facet)
      .Bool(self.isDdPsf)
      .Int32(self.centreShiftX)
      .Int32(self.centreShiftY)
      .UInt64(self.outputChannelIndex)
      .UInt64(self.outputIntervalIndex)
      .VectorUInt64(self.part_index_per_ms)
      .UInt64(self.squaredDeconvolutionIndex)
      .UInt64(self.joinedGroupIndex)
      .UInt64(self.imageCount)
      .String(self.tmpFilePrefix)
      .Double(self.imageWeight)
      .Double(self.normalizationFactor);
}

void ImagingTableEntry::Serialize(aocommon::SerialOStream& stream) const {
  SerializeImpl(*this, stream);
}

void ImagingTableEntry::Unserialize(aocommon::SerialIStream& stream) {
  SerializeImpl(*this, stream);
}

}  // namespace wsclean
