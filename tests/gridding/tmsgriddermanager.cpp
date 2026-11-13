#include <boost/test/unit_test.hpp>

#include <complex>
#include <memory>
#include <vector>

#include <aocommon/banddata.h>
#include <aocommon/multibanddata.h>

#include "../../gridding/msgridderdata.h"
#include "../../gridding/msgriddermanager.h"
#include "../../main/settings.h"
#include "../../structures/observationinfo.h"

namespace wsclean {

BOOST_AUTO_TEST_SUITE(msgriddermanager)

BOOST_AUTO_TEST_CASE(expand_and_combine_smears_each_row) {
  // When predicting with shared facet writes, each row of predicted facet
  // visibilities should be smeared for its own uvw and integration time.
  Settings settings;
  settings.applyTimeFrequencySmearing = true;
  MsGridderData gridder(settings);
  ObservationInfo observation_info;
  observation_info.phaseCentreDec = 0.5;
  constexpr double kL = 0.05;
  constexpr double kM = 0.02;
  gridder.GetVisibilityModifier().InitializeTimeFrequencySmearing(observation_info, kL, kM);

  const aocommon::BandData band(
      std::vector<aocommon::ChannelInfo>{aocommon::ChannelInfo(150e6, 1e6)}, 150e6);
  aocommon::MultiBandData bands;
  bands.AddBand(band);

  // Two rows with a different uvw and integration time, so that their smearing differs.
  constexpr size_t kNRows = 2;
  const double uvws[kNRows * 3] = {100.0, 0.0, 0.0, 2000.0, 500.0, 30.0};
  const double intervals[kNRows] = {10.0, 600.0};
  const size_t data_desc_ids[kNRows] = {0, 0};
  const size_t antennas1[kNRows] = {0, 0};
  const size_t antennas2[kNRows] = {1, 2};
  const size_t field_ids[kNRows] = {0, 0};
  const double times[kNRows] = {0.0, 0.0};
  const std::complex<float> facet_visibilities[kNRows] = {1.0f, 1.0f};
  std::complex<float> combined_visibilities[kNRows] = {0.0f, 0.0f};
  // The function locks one mutex per chunk of rows, plus one. Like in
  // MSGridderManager, the over-aligned mutexes are allocated with
  // make_unique_for_overwrite.
  constexpr size_t kMutexChunkSize = kNRows;
  const std::unique_ptr<CacheAlignedMutex[]> mutexes =
      std::make_unique_for_overwrite<CacheAlignedMutex[]>(kNRows / kMutexChunkSize + 1);

  internal::ExpandAndCombineFacetVisibilities(3, 1, kNRows, 1, bands, data_desc_ids, antennas1,
                                              antennas2, field_ids, times, uvws, intervals,
                                              facet_visibilities, gridder, combined_visibilities,
                                              mutexes.get(), kMutexChunkSize);

  for (size_t row = 0; row != kNRows; ++row) {
    std::complex<float> expected = 1.0f;
    gridder.GetVisibilityModifier().ApplyTimeFrequencySmearing(&expected, &uvws[row * 3],
                                                               intervals[row], band, 1);
    BOOST_TEST_INFO("row " << row);
    BOOST_CHECK_CLOSE_FRACTION(combined_visibilities[row].real(), expected.real(), 1e-5);
    BOOST_CHECK_SMALL(combined_visibilities[row].imag(), 1e-6f);
  }
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace wsclean
