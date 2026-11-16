
#include <boost/test/unit_test.hpp>
#include <boost/mpl/list.hpp>

#include "../../gridding/visibilitymodifier.h"
#include "../../structures/observationinfo.h"

namespace wsclean {

BOOST_AUTO_TEST_SUITE(visibility_modifier)

namespace {
constexpr size_t kNChannels = 4;
constexpr size_t kNStations = 2;
constexpr size_t kAntenna1 = 0;
constexpr size_t kAntenna2 = 1;
constexpr size_t kMsIndex = 0;
constexpr size_t kNPolarizations = 2;
constexpr float kWeights[kNPolarizations * kNChannels] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
constexpr float kImageWeights[kNChannels] = {1.0, 1.0, 1.0, 1.0};
constexpr size_t kTimeOffset = 0;
const std::vector<aocommon::ChannelInfo> kChannels{
    aocommon::ChannelInfo(150e6, 1e6),
    aocommon::ChannelInfo(151e6, 1e6),
    aocommon::ChannelInfo(152e6, 1e6),
    aocommon::ChannelInfo(153e6, 1e6),
};
const aocommon::BandData kFullBand(kChannels, 150e6);

}  // namespace

BOOST_AUTO_TEST_CASE(get_solution_response_for_bda_row) {
  std::vector<aocommon::ChannelInfo> channels1{kChannels[0], kChannels[2], kChannels[3]};
  const aocommon::BandData band1(channels1, kChannels[0].Frequency());
  const aocommon::BandData band2 = kFullBand;
  std::vector<aocommon::ChannelInfo> channels3{kChannels[1], kChannels[3]};
  const aocommon::BandData band3(channels3, kChannels[0].Frequency());

  constexpr size_t kDataDescId1 = 0;
  constexpr size_t kDataDescId2 = 1;
  constexpr size_t kDataDescId3 = 2;

  aocommon::MultiBandData bands;
  bands.SetBand(kDataDescId1, band1);
  bands.SetBand(kDataDescId2, band2);
  bands.SetBand(kDataDescId3, band3);

  const aocommon::JaggedArray<uint32_t> interpolation_table = MakeChannelInterpolationTable(bands);

  BOOST_REQUIRE_EQUAL(interpolation_table[kDataDescId1].size(), 3);
  BOOST_CHECK_EQUAL(interpolation_table[kDataDescId1][0], 0);
  BOOST_CHECK_EQUAL(interpolation_table[kDataDescId1][1], 2);
  BOOST_CHECK_EQUAL(interpolation_table[kDataDescId1][2], 3);

  BOOST_REQUIRE_EQUAL(interpolation_table[kDataDescId2].size(), 4);
  BOOST_CHECK_EQUAL(interpolation_table[kDataDescId2][0], 0);
  BOOST_CHECK_EQUAL(interpolation_table[kDataDescId2][1], 1);
  BOOST_CHECK_EQUAL(interpolation_table[kDataDescId2][2], 2);
  BOOST_CHECK_EQUAL(interpolation_table[kDataDescId2][3], 3);

  BOOST_REQUIRE_EQUAL(interpolation_table[kDataDescId3].size(), 2);
  BOOST_CHECK_EQUAL(interpolation_table[kDataDescId3][0], 1);
  BOOST_CHECK_EQUAL(interpolation_table[kDataDescId3][1], 3);

  const std::vector<aocommon::MC2x2F> beam_response(kNStations * kNChannels,
                                                    aocommon::MC2x2F(1.0, 0.0, 0.0, 1.0));
  std::vector<std::complex<float>> gain_response;
  for (size_t antenna = 0; antenna != kNStations; ++antenna) {
    for (size_t ch = 0; ch != kNChannels; ++ch) {
      gain_response.push_back(ch + 2 + antenna * 3);
      gain_response.push_back(0.0);
      gain_response.push_back(0.0);
      gain_response.push_back(ch + 3 + antenna * 3);
    }
  }
  VisibilityModifier modifier;
  std::vector<schaapcommon::h5parm::GainType> gain_types{
      schaapcommon::h5parm::GainType::kFullJones};
  modifier.SetH5Parm({}, {}, {}, gain_types);
  modifier.InitializeMockResponse(kNStations, bands, beam_response, gain_response);

  const auto [gains_a1, gains_a2] = modifier.GetParmResponseForRow(
      kMsIndex, kDataDescId1, kNStations, kAntenna1, kAntenna2, kTimeOffset);

  // First antenna, channel 0
  BOOST_CHECK_CLOSE_FRACTION(gains_a1[0].real(), 2.0, 1e-5);
  BOOST_CHECK_CLOSE_FRACTION(gains_a1[3].real(), 3.0, 1e-5);
  // First antenna, channel 1 is interpolated from channel 2
  BOOST_CHECK_CLOSE_FRACTION(gains_a1[4].real(), 4.0, 1e-5);
  BOOST_CHECK_CLOSE_FRACTION(gains_a1[7].real(), 5.0, 1e-5);
  // First antenna, channel 2 is interpolated from channel 3
  BOOST_CHECK_CLOSE_FRACTION(gains_a1[8].real(), 5.0, 1e-5);
  BOOST_CHECK_CLOSE_FRACTION(gains_a1[11].real(), 6.0, 1e-5);

  // Second antenna, channel 0
  BOOST_CHECK_CLOSE_FRACTION(gains_a2[0].real(), 5.0, 1e-5);
  BOOST_CHECK_CLOSE_FRACTION(gains_a2[3].real(), 6.0, 1e-5);
  // Second antenna, channel 1 is interpolated from channel 2
  BOOST_CHECK_CLOSE_FRACTION(gains_a2[4].real(), 7.0, 1e-5);
  BOOST_CHECK_CLOSE_FRACTION(gains_a2[7].real(), 8.0, 1e-5);
  // Second antenna, channel 2 is interpolated from channel 3
  BOOST_CHECK_CLOSE_FRACTION(gains_a2[8].real(), 8.0, 1e-5);
  BOOST_CHECK_CLOSE_FRACTION(gains_a2[11].real(), 9.0, 1e-5);

  const auto [gains_b1, gains_b2] = modifier.GetParmResponseForRow(
      kMsIndex, kDataDescId2, kNStations, kAntenna1, kAntenna2, kTimeOffset);

  // kDataDescId2 is the band thas has most channels, and so the interpolation output is the same as
  // the input
  for (size_t ch = 0; ch != kNChannels; ++ch) {
    const size_t index = ch * 4;
    BOOST_CHECK_CLOSE_FRACTION(gains_b1[index + 0].real(), ch + 2 + 0 * 3, 1e-5);
    BOOST_CHECK_CLOSE_FRACTION(gains_b1[index + 3].real(), ch + 3 + 0 * 3, 1e-5);
    BOOST_CHECK_CLOSE_FRACTION(gains_b2[index + 0].real(), ch + 2 + 1 * 3, 1e-5);
    BOOST_CHECK_CLOSE_FRACTION(gains_b2[index + 3].real(), ch + 3 + 1 * 3, 1e-5);
  }

  const auto [gains_c1, gains_c2] = modifier.GetParmResponseForRow(
      kMsIndex, kDataDescId3, kNStations, kAntenna1, kAntenna2, kTimeOffset);

  // First antenna, channel 0 is interpolated from channel 1
  BOOST_CHECK_CLOSE_FRACTION(gains_c1[0].real(), 3.0, 1e-5);
  BOOST_CHECK_CLOSE_FRACTION(gains_c1[3].real(), 4.0, 1e-5);
  // First antenna, channel 1 is interpolated from channel 3
  BOOST_CHECK_CLOSE_FRACTION(gains_c1[4].real(), 5.0, 1e-5);
  BOOST_CHECK_CLOSE_FRACTION(gains_c1[7].real(), 6.0, 1e-5);

  // Second antenna, channel 0 is interpolated from channel 1
  BOOST_CHECK_CLOSE_FRACTION(gains_c2[0].real(), 6.0, 1e-5);
  BOOST_CHECK_CLOSE_FRACTION(gains_c2[3].real(), 7.0, 1e-5);
  // Second antenna, channel 1 is interpolated from channel 3
  BOOST_CHECK_CLOSE_FRACTION(gains_c2[4].real(), 8.0, 1e-5);
  BOOST_CHECK_CLOSE_FRACTION(gains_c2[7].real(), 9.0, 1e-5);
}

BOOST_AUTO_TEST_CASE(apply_smearing) {
  ObservationInfo observation_info;
  observation_info.phaseCentreDec = 0.5 * M_PI;
  observation_info.phaseCentreRA = 0.0;

  std::vector<aocommon::ChannelInfo> channels{kChannels[0], kChannels[1], kChannels[2],
                                              kChannels[3]};
  const aocommon::BandData band(channels, kChannels[0].Frequency());

  constexpr size_t kNPol = 2;
  std::vector<std::complex<float>> data(kNPol * band.ChannelCount(), 1.0);
  const double uvw[3] = {4000.0, 1000.0, 0.0};

  VisibilityModifier modifier;
  // This will correct for the phase centre, so there is no smearing
  modifier.InitializeTimeFrequencySmearing(observation_info, 0.0, 0.0);

  constexpr double kInterval1 = 400.0;
  modifier.ApplyTimeFrequencySmearing(data.data(), uvw, kInterval1, band, 2);

  for (std::complex<float> v : data) {
    BOOST_CHECK_CLOSE_FRACTION(v.real(), 1.0f, 1e-5);
  }

  // Move a few 1/100s of radians away to observe some smearing
  modifier.InitializeTimeFrequencySmearing(observation_info, 0.02, 0.01);
  modifier.ApplyTimeFrequencySmearing(data.data(), uvw, kInterval1, band, 2);
  constexpr float kExpected1[4] = {0.742889881, 0.741412997, 0.739928067, 0.73843509};
  for (size_t i = 0; i != data.size(); ++i) {
    BOOST_CHECK_CLOSE_FRACTION(data[i].real(), kExpected1[i / kNPol], 1e-5);
  }

  // Same test, but using a smaller interval to make sure smearing decreases
  data.assign(data.size(), 1.0f);
  constexpr double kInterval2 = 50.0;
  modifier.ApplyTimeFrequencySmearing(data.data(), uvw, kInterval2, band, 2);
  constexpr float kExpected2[4] = {0.856328249, 0.856303155, 0.856277883, 0.856252432};
  for (size_t i = 0; i != data.size(); ++i) {
    BOOST_CHECK_CLOSE_FRACTION(data[i].real(), kExpected2[i / kNPol], 1e-5);
  }
}

BOOST_AUTO_TEST_CASE(apply_smearing_with_unequal_channel_widths) {
  ObservationInfo observation_info;
  observation_info.phaseCentreDec = 0.5 * M_PI;
  observation_info.phaseCentreRA = 0.0;

  // Frequency BDA makes the last channel of a band wider when the averaging
  // factor does not divide the number of channels. Every channel should be
  // smeared like a channel of a band in which all channels have its width.
  const std::vector<double> frequencies{150.0e6, 151.0e6, 152.5e6};
  constexpr double kNarrowWidth = 1.0e6;
  constexpr double kWideWidth = 2.0e6;
  std::vector<aocommon::ChannelInfo> narrow_channels;
  std::vector<aocommon::ChannelInfo> wide_channels;
  for (double frequency : frequencies) {
    narrow_channels.emplace_back(frequency, kNarrowWidth);
    wide_channels.emplace_back(frequency, kWideWidth);
  }
  const std::vector<aocommon::ChannelInfo> bda_channels{narrow_channels[0], narrow_channels[1],
                                                        wide_channels[2]};
  const aocommon::BandData narrow_band(narrow_channels, frequencies[0]);
  const aocommon::BandData wide_band(wide_channels, frequencies[0]);
  const aocommon::BandData bda_band(bda_channels, frequencies[0]);

  VisibilityModifier modifier;
  modifier.InitializeTimeFrequencySmearing(observation_info, 0.02, 0.01);
  const double uvw[3] = {4000.0, 1000.0, 0.0};
  constexpr double kInterval = 50.0;

  const auto smear = [&](const aocommon::BandData& band) {
    std::vector<std::complex<float>> data(band.ChannelCount(), 1.0f);
    modifier.ApplyTimeFrequencySmearing(data.data(), uvw, kInterval, band, 1);
    return data;
  };
  const std::vector<std::complex<float>> narrow = smear(narrow_band);
  const std::vector<std::complex<float>> wide = smear(wide_band);
  const std::vector<std::complex<float>> bda = smear(bda_band);

  BOOST_CHECK_CLOSE_FRACTION(bda[0].real(), narrow[0].real(), 1.0e-6);
  BOOST_CHECK_CLOSE_FRACTION(bda[1].real(), narrow[1].real(), 1.0e-6);
  BOOST_CHECK_CLOSE_FRACTION(bda[2].real(), wide[2].real(), 1.0e-6);
  // The wide channel is smeared considerably more than a narrow channel.
  BOOST_CHECK_LT(wide[2].real(), 0.7f * narrow[2].real());

  for (size_t channel = 0; channel != bda.size(); ++channel) {
    BOOST_CHECK_CLOSE_FRACTION(
        modifier.TimeFrequencySmearingFactor(uvw, kInterval, bda_band, channel),
        bda[channel].real(), 1.0e-6);
  }
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace wsclean
