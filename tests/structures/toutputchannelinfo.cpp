#include "../../structures/outputchannelinfo.h"

#include <limits>
#include <vector>

#include <aocommon/io/serialistream.h>
#include <aocommon/io/serialostream.h>
#include <aocommon/matrix2x2diag.h>

#include <boost/test/unit_test.hpp>

namespace wsclean {

namespace {
AverageCorrection MakeCorrection(float gain) {
  AverageCorrection correction;
  const aocommon::MC2x2FDiag gains(gain, gain);
  correction.Add<GainMode::kXX>(gains, gains, 1.0);
  return correction;
}

// Gives every field of info a value that differs from base.
OutputChannelInfo MakeInfo(size_t n_facets, size_t n_dd_psfs, double base) {
  OutputChannelInfo info(n_facets, n_dd_psfs);
  info.weight = base + 1.0;
  info.normalizationFactor = base + 2.0;
  info.wGridSize = base + 3;
  info.visibilityCount = base + 4;
  info.effectiveVisibilityCount = base + 5.0;
  info.visibilityWeightSum = base + 6.0;
  info.beamMaj = base + 7.0;
  info.beamMin = base + 8.0;
  info.beamPA = base + 9.0;
  info.beamSizeEstimate = base + 10.0;
  info.theoreticBeamSize = base + 11.0;
  info.psfNormalizationFactor = base + 12.0;
  info.centralPsfIndex = base + 13;
  for (size_t i = 0; i != n_facets; ++i) {
    info.averageFacetCorrection[i] = MakeCorrection(base + 20.0 + i);
    info.averageFacetCorrectionWithSmearing[i] = MakeCorrection(base + 30.0 + i);
    info.averageBeamFacetCorrection[i] = MakeCorrection(base + 40.0 + i);
  }
  for (size_t i = 0; i != n_dd_psfs; ++i) {
    info.averageDdPsfCorrection[i] = MakeCorrection(base + 60.0 + i);
  }
  return info;
}

void CheckBeamInfoEqual(const OutputChannelInfo& a, const OutputChannelInfo& b) {
  BOOST_CHECK_EQUAL(a.beamMaj, b.beamMaj);
  BOOST_CHECK_EQUAL(a.beamMin, b.beamMin);
  BOOST_CHECK_EQUAL(a.beamPA, b.beamPA);
  BOOST_CHECK_EQUAL(a.theoreticBeamSize, b.theoreticBeamSize);
  BOOST_CHECK_EQUAL(a.psfNormalizationFactor, b.psfNormalizationFactor);
  BOOST_CHECK_EQUAL(a.centralPsfIndex, b.centralPsfIndex);
}

void CheckCommonInfoEqual(const OutputChannelInfo& a, const OutputChannelInfo& b) {
  BOOST_CHECK_EQUAL(a.weight, b.weight);
  BOOST_CHECK_EQUAL(a.normalizationFactor, b.normalizationFactor);
  BOOST_CHECK_EQUAL(a.wGridSize, b.wGridSize);
  BOOST_CHECK_EQUAL(a.visibilityCount, b.visibilityCount);
  BOOST_CHECK_EQUAL(a.effectiveVisibilityCount, b.effectiveVisibilityCount);
  BOOST_CHECK_EQUAL(a.visibilityWeightSum, b.visibilityWeightSum);
  BOOST_CHECK_EQUAL(a.beamSizeEstimate, b.beamSizeEstimate);
}

double StokesI(const AverageCorrection& correction) { return correction.GetStokesIValue(); }
}  // namespace

BOOST_AUTO_TEST_SUITE(output_channel_info)

BOOST_AUTO_TEST_CASE(serialization) {
  const OutputChannelInfo a = MakeInfo(3, 2, 100.0);

  aocommon::SerialOStream ostr;
  a.Serialize(ostr);
  OutputChannelInfo b;
  aocommon::SerialIStream istr(std::move(ostr));
  b.Unserialize(istr);

  CheckCommonInfoEqual(a, b);
  CheckBeamInfoEqual(a, b);
  BOOST_REQUIRE_EQUAL(b.averageFacetCorrection.size(), 3u);
  BOOST_REQUIRE_EQUAL(b.averageFacetCorrectionWithSmearing.size(), 3u);
  BOOST_REQUIRE_EQUAL(b.averageBeamFacetCorrection.size(), 3u);
  BOOST_REQUIRE_EQUAL(b.averageDdPsfCorrection.size(), 2u);
  for (size_t i = 0; i != 3; ++i) {
    BOOST_CHECK_EQUAL(StokesI(b.averageFacetCorrection[i]), StokesI(a.averageFacetCorrection[i]));
    BOOST_CHECK_EQUAL(StokesI(b.averageFacetCorrectionWithSmearing[i]),
                      StokesI(a.averageFacetCorrectionWithSmearing[i]));
    BOOST_CHECK_EQUAL(StokesI(b.averageBeamFacetCorrection[i]),
                      StokesI(a.averageBeamFacetCorrection[i]));
  }
  for (size_t i = 0; i != 2; ++i) {
    BOOST_CHECK_EQUAL(StokesI(b.averageDdPsfCorrection[i]), StokesI(a.averageDdPsfCorrection[i]));
  }
}

BOOST_AUTO_TEST_CASE(merge_facets) {
  const OutputChannelInfo original = MakeInfo(3, 2, 0.0);
  OutputChannelInfo destination = original;
  const OutputChannelInfo source = MakeInfo(3, 2, 1000.0);

  destination.Merge(source, {0, 2}, false, false);

  CheckCommonInfoEqual(destination, source);
  // The beam info is not overridden.
  CheckBeamInfoEqual(destination, original);
  // Only facets 0 and 2 are copied.
  for (size_t i : {0, 2}) {
    BOOST_CHECK_EQUAL(StokesI(destination.averageFacetCorrection[i]),
                      StokesI(source.averageFacetCorrection[i]));
    BOOST_CHECK_EQUAL(StokesI(destination.averageFacetCorrectionWithSmearing[i]),
                      StokesI(source.averageFacetCorrectionWithSmearing[i]));
    BOOST_CHECK_EQUAL(StokesI(destination.averageBeamFacetCorrection[i]),
                      StokesI(source.averageBeamFacetCorrection[i]));
  }
  BOOST_CHECK_EQUAL(StokesI(destination.averageFacetCorrection[1]),
                    StokesI(original.averageFacetCorrection[1]));
  BOOST_CHECK_EQUAL(StokesI(destination.averageFacetCorrectionWithSmearing[1]),
                    StokesI(original.averageFacetCorrectionWithSmearing[1]));
  BOOST_CHECK_EQUAL(StokesI(destination.averageBeamFacetCorrection[1]),
                    StokesI(original.averageBeamFacetCorrection[1]));
  // DD psf corrections are left alone.
  for (size_t i = 0; i != 2; ++i) {
    BOOST_CHECK_EQUAL(StokesI(destination.averageDdPsfCorrection[i]),
                      StokesI(original.averageDdPsfCorrection[i]));
  }
}

BOOST_AUTO_TEST_CASE(merge_dd_psfs) {
  const OutputChannelInfo original = MakeInfo(1, 3, 0.0);
  OutputChannelInfo destination = original;
  const OutputChannelInfo source = MakeInfo(1, 3, 1000.0);

  destination.Merge(source, {1}, true, true);

  CheckCommonInfoEqual(destination, source);
  CheckBeamInfoEqual(destination, source);
  BOOST_CHECK_EQUAL(StokesI(destination.averageDdPsfCorrection[0]),
                    StokesI(original.averageDdPsfCorrection[0]));
  BOOST_CHECK_EQUAL(StokesI(destination.averageDdPsfCorrection[1]),
                    StokesI(source.averageDdPsfCorrection[1]));
  BOOST_CHECK_EQUAL(StokesI(destination.averageDdPsfCorrection[2]),
                    StokesI(original.averageDdPsfCorrection[2]));
  // Facet corrections are left alone, even for an index in facet_indices.
  BOOST_CHECK_EQUAL(StokesI(destination.averageFacetCorrection[0]),
                    StokesI(original.averageFacetCorrection[0]));
  BOOST_CHECK_EQUAL(StokesI(destination.averageFacetCorrectionWithSmearing[0]),
                    StokesI(original.averageFacetCorrectionWithSmearing[0]));
  BOOST_CHECK_EQUAL(StokesI(destination.averageBeamFacetCorrection[0]),
                    StokesI(original.averageBeamFacetCorrection[0]));
}

BOOST_AUTO_TEST_CASE(smallest_theoretic_beam_size) {
  OutputChannelInfo one;
  one.theoreticBeamSize = 1.0;
  OutputChannelInfo two;
  two.theoreticBeamSize = 2.0;
  OutputChannelInfo nan;
  nan.theoreticBeamSize = std::numeric_limits<double>::quiet_NaN();

  double result = SmallestTheoreticBeamSize({});
  BOOST_CHECK(std::isnan(result));

  result = SmallestTheoreticBeamSize({one});
  BOOST_CHECK_EQUAL(result, 1.0);

  result = SmallestTheoreticBeamSize({nan});
  BOOST_CHECK(std::isnan(result));

  result = SmallestTheoreticBeamSize({one, two});
  BOOST_CHECK_EQUAL(result, 1.0);

  result = SmallestTheoreticBeamSize({two, nan, one});
  BOOST_CHECK_EQUAL(result, 1.0);
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace wsclean
