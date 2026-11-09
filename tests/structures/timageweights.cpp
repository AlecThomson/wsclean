#include "../../structures/imageweights.h"

#include <vector>

#include <boost/test/unit_test.hpp>

#include <aocommon/banddata.h>

#include "../../msproviders/inmemoryprovider.h"
#include "../../structures/inmemorypart.h"

namespace wsclean {
namespace {
constexpr size_t kWidth = 64;
constexpr size_t kHeight = 32;
constexpr double kPixelScale = 1.0e-3;

ImageWeights MakeWeights() {
  return ImageWeights(WeightMode(WeightClass::Uniform), kWidth, kHeight, kPixelScale, kPixelScale,
                      false, 1.0);
}

std::vector<double> GetGrid(const ImageWeights& weights) {
  std::vector<double> grid(weights.Width() * weights.Height());
  weights.GetGrid(grid.data());
  return grid;
}
}  // namespace

BOOST_AUTO_TEST_SUITE(image_weights)

BOOST_AUTO_TEST_CASE(grid_ms_provider) {
  InMemoryPart data;
  data.info = std::make_shared<InMemoryInfo>();
  data.is_regular = true;
  data.polarization = aocommon::PolarizationEnum::DiagonalInstrumental;
  const std::vector<aocommon::ChannelInfo> channels{
      {100.0e6, 1.0e6}, {120.0e6, 1.0e6}, {140.0e6, 1.0e6}};
  data.selected_bands.SetBand(0, aocommon::BandData(channels, channels[0].Frequency()));
  data.meta_data = std::make_shared<std::vector<MSProvider::MetaData>>();
  // The second row has a negative v, the third row is partly outside the grid.
  const std::vector<std::pair<double, double>> uvs{{30.0, 200.0}, {-40.0, -100.0}, {1200.0, 600.0}};
  for (size_t row = 0; row != uvs.size(); ++row) {
    MSProvider::MetaData& meta_data = data.meta_data->emplace_back();
    meta_data.u_in_m = uvs[row].first;
    meta_data.v_in_m = uvs[row].second;
    InMemoryPartRow& part_row = data.rows.emplace_back();
    part_row.data_model_weights.Resize(channels.size() * 2);
    for (size_t i = 0; i != channels.size() * 2; ++i) part_row.Weights()[i] = row * 10.0 + i;
  }
  InMemoryProvider provider(data);

  ImageWeights weights = MakeWeights();
  weights.Grid(provider);

  ImageWeights expected = MakeWeights();
  for (size_t row = 0; row != uvs.size(); ++row) {
    for (size_t channel = 0; channel != channels.size(); ++channel) {
      const double wavelength = data.selected_bands[0].ChannelWavelength(channel);
      for (size_t p = 0; p != 2; ++p) {
        expected.Grid(uvs[row].first / wavelength, uvs[row].second / wavelength,
                      data.rows[row].Weights()[channel * 2 + p]);
      }
    }
  }
  BOOST_CHECK(GetGrid(weights) == GetGrid(expected));
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace wsclean
