#ifndef OUTPUT_CHANNEL_INFO_H
#define OUTPUT_CHANNEL_INFO_H

#include <cmath>
#include <cstring>
#include <limits>
#include <vector>

#include <aocommon/io/serialistream.h>
#include <aocommon/io/serialostream.h>

#include "../gridding/averagecorrection.h"

namespace wsclean {

struct OutputChannelInfo {
  OutputChannelInfo(size_t n_facets = 0, size_t n_dd_psfs = 0)
      : averageFacetCorrection(n_facets),
        averageFacetCorrectionWithSmearing(n_facets),
        averageBeamFacetCorrection(n_facets),
        averageDdPsfCorrection(n_dd_psfs) {}
  double weight = 0.0;
  double normalizationFactor = 1.0;
  std::size_t wGridSize = 0;
  std::size_t visibilityCount = 0;
  double effectiveVisibilityCount = 0.0;
  double visibilityWeightSum = 0.0;
  double beamMaj = 0.0;
  double beamMin = 0.0;
  double beamPA = 0.0;
  // The beam size estimate is calculated from the longest baseline, and used
  // as initial value when fitting the (accurate) beam
  double beamSizeEstimate = 0.0;
  double theoreticBeamSize = 0.0;
  double psfNormalizationFactor = 1.0;
  // For dd psf mode, this is the facet index that holds the central
  // psf.
  std::size_t centralPsfIndex = 0;
  // See VisibilityModifier for an explanation
  std::vector<AverageCorrection> averageFacetCorrection;
  std::vector<AverageCorrection> averageFacetCorrectionWithSmearing;
  std::vector<AverageCorrection> averageBeamFacetCorrection;
  // Same as averageFacetCorrection, but then for the DD PSF facets
  std::vector<AverageCorrection> averageDdPsfCorrection;

  void Serialize(aocommon::SerialOStream& stream) const { SerializeImpl(*this, stream); }
  void Unserialize(aocommon::SerialIStream& stream) { SerializeImpl(*this, stream); }

  /**
   * Merges the channel info that results from one gridding call into this
   * channel info. Gridding results are produced for a subset of the facets of
   * a channel, from a copy of the channel info taken when the job was created.
   * Simply assigning such a result would discard the updates of results for
   * other facets, so only the values that the result is responsible for are
   * copied.
   *
   * @param facet_indices The facets that the result covers. For direction
   * dependent PSFs these index the direction dependent PSF corrections.
   * @param overrides_beam_info True if the result holds the beam fitting result
   * (or beam estimate): only one result of a job does so.
   */
  void Merge(const OutputChannelInfo& source, const std::vector<size_t>& facet_indices,
             bool is_dd_psf, bool overrides_beam_info) {
    weight = source.weight;
    normalizationFactor = source.normalizationFactor;
    wGridSize = source.wGridSize;
    visibilityCount = source.visibilityCount;
    effectiveVisibilityCount = source.effectiveVisibilityCount;
    visibilityWeightSum = source.visibilityWeightSum;
    beamSizeEstimate = source.beamSizeEstimate;
    if (overrides_beam_info) {
      beamMaj = source.beamMaj;
      beamMin = source.beamMin;
      beamPA = source.beamPA;
      theoreticBeamSize = source.theoreticBeamSize;
      psfNormalizationFactor = source.psfNormalizationFactor;
      centralPsfIndex = source.centralPsfIndex;
    }
    for (const size_t index : facet_indices) {
      if (is_dd_psf) {
        averageDdPsfCorrection[index] = source.averageDdPsfCorrection[index];
      } else {
        averageFacetCorrection[index] = source.averageFacetCorrection[index];
        averageFacetCorrectionWithSmearing[index] =
            source.averageFacetCorrectionWithSmearing[index];
        averageBeamFacetCorrection[index] = source.averageBeamFacetCorrection[index];
      }
    }
  }

 private:
  template <typename Self, typename Stream>
  static void SerializeImpl(Self&& self, Stream& stream) {
    stream.Double(self.weight)
        .Double(self.normalizationFactor)
        .UInt64(self.wGridSize)
        .UInt64(self.visibilityCount)
        .Double(self.effectiveVisibilityCount)
        .Double(self.visibilityWeightSum)
        .Double(self.beamMaj)
        .Double(self.beamMin)
        .Double(self.beamPA)
        .Double(self.beamSizeEstimate)
        .Double(self.theoreticBeamSize)
        .Double(self.psfNormalizationFactor)
        .UInt64(self.centralPsfIndex)
        .ObjectVector(self.averageFacetCorrection)
        .ObjectVector(self.averageFacetCorrectionWithSmearing)
        .ObjectVector(self.averageBeamFacetCorrection)
        .ObjectVector(self.averageDdPsfCorrection);
  }
};

/**
 * Calculate the smallest "theoretic" beam size in a vector of channels.
 * Non-finite/NaN values are skipped. If no finite values are present,
 * NaN is returned.
 */
inline double SmallestTheoreticBeamSize(const std::vector<OutputChannelInfo>& channels) {
  double smallest_theoretic_beam_size = std::numeric_limits<double>::max();
  for (const OutputChannelInfo& channel : channels) {
    const double value = channel.theoreticBeamSize;
    if (std::isfinite(value)) {
      smallest_theoretic_beam_size = std::min(smallest_theoretic_beam_size, value);
    }
  }
  return (smallest_theoretic_beam_size == std::numeric_limits<double>::max())
             ? std::numeric_limits<double>::quiet_NaN()
             : smallest_theoretic_beam_size;
}

}  // namespace wsclean

#endif
