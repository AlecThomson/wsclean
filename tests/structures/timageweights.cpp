#include "../../structures/imageweights.h"

#include <memory>
#include <tuple>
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

std::vector<float> GetGrid(const ImageWeights& weights) {
  std::vector<float> grid(weights.Width() * weights.Height());
  weights.GetGrid(grid.data());
  return grid;
}
}  // namespace

BOOST_AUTO_TEST_SUITE(image_weights)

BOOST_AUTO_TEST_CASE(uv_to_xy_conversion) {
  constexpr double kUCellStep = 1.0 / (kPixelScale * kWidth);
  constexpr double kVCellStep = 1.0 / (kPixelScale * kHeight);
  constexpr int kXOrigin = kWidth / 2;
  ImageWeights weights = MakeWeights();

  std::pair<int, int> xy = weights.UvToXy(0.0, 0.0);
  BOOST_CHECK_EQUAL(xy.first, kXOrigin);
  BOOST_CHECK_EQUAL(xy.second, 0);

  xy = weights.UvToXy(kUCellStep, kVCellStep);
  BOOST_CHECK_EQUAL(xy.first, kXOrigin + 1);
  BOOST_CHECK_EQUAL(xy.second, 1);

  xy = weights.UvToXy(-kUCellStep, -kVCellStep);
  BOOST_CHECK_EQUAL(xy.first, kXOrigin + 1);
  BOOST_CHECK_EQUAL(xy.second, 1);

  xy = weights.UvToXy(kUCellStep, -kVCellStep);
  BOOST_CHECK_EQUAL(xy.first, kXOrigin - 1);
  BOOST_CHECK_EQUAL(xy.second, 1);
}

BOOST_AUTO_TEST_CASE(conversion_consistency) {
  constexpr double kUCellStep = 1.0 / (kPixelScale * kWidth);
  constexpr double kVCellStep = 1.0 / (kPixelScale * kHeight);
  constexpr int kXOrigin = kWidth / 2;
  ImageWeights weights = MakeWeights();

  std::pair<double, double> uv = weights.XyToUv(kXOrigin, 0);
  std::pair<int, int> xy = weights.UvToXy(uv.first, uv.second);
  BOOST_CHECK_EQUAL(xy.first, kXOrigin);
  BOOST_CHECK_EQUAL(xy.second, 0);

  // Make sure coordinates are correctly rounded: [-0.5:0.5) around a uv cell
  // should be placed in the same bin.
  uv = weights.XyToUv(kXOrigin, 0);
  xy = weights.UvToXy(uv.first + kUCellStep * 0.4, uv.second + kVCellStep * 0.4);
  BOOST_CHECK_EQUAL(xy.first, kXOrigin);
  BOOST_CHECK_EQUAL(xy.second, 0);

  uv = weights.XyToUv(kXOrigin, 0);
  xy = weights.UvToXy(uv.first - kUCellStep * 0.4, uv.second - kVCellStep * 0.4);
  BOOST_CHECK_EQUAL(xy.first, kXOrigin);
  BOOST_CHECK_EQUAL(xy.second, 0);

  // Check folding: X at origin should stay at the origin
  uv = weights.XyToUv(kXOrigin, 0);
  xy = weights.UvToXy(uv.first, -uv.second);
  BOOST_CHECK_EQUAL(xy.first, kXOrigin);
  BOOST_CHECK_EQUAL(xy.second, 0);

  // Check folding: Flipping v with x at the origin should not change x
  uv = weights.XyToUv(kXOrigin, 1);
  xy = weights.UvToXy(uv.first, -uv.second);
  BOOST_CHECK_EQUAL(xy.first, kXOrigin);
  BOOST_CHECK_EQUAL(xy.second, 1);

  // Check folding: Flipping v with non-zero x should flip x
  uv = weights.XyToUv(kXOrigin + 1, 1);
  xy = weights.UvToXy(uv.first, -uv.second);
  BOOST_CHECK_EQUAL(xy.first, kXOrigin - 1);
  BOOST_CHECK_EQUAL(xy.second, 1);
}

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
  const std::string kFilename = "";
  InMemoryProvider provider(data, kFilename);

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

BOOST_AUTO_TEST_CASE(add) {
  ImageWeights weights = MakeWeights();
  ImageWeights other_a = MakeWeights();
  ImageWeights other_b = MakeWeights();
  ImageWeights expected = MakeWeights();
  weights.Grid(10.0, 20.0, 1.0);
  other_a.Grid(10.0, 20.0, 2.0);
  other_b.Grid(-30.0, -40.0, 4.0);
  for (const auto& [u, v, weight] :
       {std::tuple{10.0, 20.0, 1.0}, std::tuple{10.0, 20.0, 2.0}, std::tuple{-30.0, -40.0, 4.0}}) {
    expected.Grid(u, v, weight);
  }
  weights.Add({&other_a, &other_b});
  BOOST_CHECK(GetGrid(weights) == GetGrid(expected));
}

BOOST_AUTO_TEST_CASE(add_several_blocks) {
  // Large enough that ImageWeights::Add() adds it in several blocks, the last one only partly full.
  static constexpr size_t kLargeWidth = 128;
  static constexpr size_t kLargeHeight = 160;
  const auto make_weights = [](double value) {
    auto weights =
        std::make_unique<ImageWeights>(WeightMode(WeightClass::Uniform), kLargeWidth, kLargeHeight,
                                       kPixelScale, kPixelScale, false, 1.0);
    weights->SetAllValues(value);
    return weights;
  };
  const std::unique_ptr<ImageWeights> weights = make_weights(1.0);
  const std::unique_ptr<ImageWeights> other_a = make_weights(2.0);
  const std::unique_ptr<ImageWeights> other_b = make_weights(4.0);
  weights->Add({other_a.get(), other_b.get()});
  BOOST_CHECK(GetGrid(*weights) == std::vector<float>(kLargeWidth * kLargeHeight, 7.0));
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace wsclean
