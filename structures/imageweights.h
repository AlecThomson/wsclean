#ifndef IMAGE_WEIGHTS_H
#define IMAGE_WEIGHTS_H

#include <cassert>
#include <cstddef>
#include <complex>
#include <vector>

#include <aocommon/io/serialstreamfwd.h>
#include <aocommon/constants.h>

#include <casacore/ms/MeasurementSets/MeasurementSet.h>

#include "msselection.h"
#include "weightmode.h"

namespace aocommon {
class MultiBandData;
}

namespace wsclean {

class MSProvider;
class MSReader;

/**
 * The settings to make ImageWeights with: the weighting mode, grid size, pixel scales and
 * whether the weights are used as a taper. Unlike the weights themselves it is small, so a job can
 * take it to another node and make the weights there.
 */
struct ImageWeightsLayout {
  WeightMode weight_mode = WeightMode(WeightClass::Uniform);
  size_t image_width = 0;
  size_t image_height = 0;
  double pixel_scale_x = 0.0;
  double pixel_scale_y = 0.0;
  bool weights_as_taper = false;

  // An estimate of the memory that the weights use.
  size_t MemorySize() const {
    const double super_weight = weight_mode.SuperWeight();
    return static_cast<size_t>(sizeof(float) * (image_width / super_weight) *
                               (image_height / super_weight) / 2);
  }

  void Serialize(aocommon::SerialOStream& stream) const;
  void Unserialize(aocommon::SerialIStream& stream);
};

class ImageWeights {
 public:
  /**
   * Constructor to be used when needing to unserialize an object.
   */
  ImageWeights() = default;

  explicit ImageWeights(const ImageWeightsLayout& layout)
      : ImageWeights(layout.weight_mode, layout.image_width, layout.image_height,
                     layout.pixel_scale_x, layout.pixel_scale_y, layout.weights_as_taper,
                     layout.weight_mode.SuperWeight()) {}

  ImageWeights(const WeightMode& weightMode, size_t imageWidth, size_t imageHeight,
               double pixelScaleX, double pixelScaleY, bool weightsAsTaper, double superWeight);

  ImageWeights(const ImageWeights&) = delete;
  ImageWeights& operator=(const ImageWeights&) = delete;

  float GetWeight(double u, double v) const { return sampleGridValue(u, v); }

  void Grid(MSProvider& ms);
  void Grid(double u, double v, float weight) {
    const auto [x, y] = UvToXy(u, v);

    if (isWithinLimits(x, y)) {
      _grid[size_t(x) + size_t(y) * _gridWidth] += weight;
      _totalSum += weight;
    }
  }

  // Adds the weights of other grids, in the given order. They must have the same layout as this
  // grid, and FinishGridding() must not have been called on any of them.
  void Add(const std::vector<const ImageWeights*>& others);

  void FinishGridding();

  void SetMaxUVRange(double maxUVInLambda);
  void SetMinUVRange(double minUVInLambda);
  void SetGaussianTaper(double beamSize);
  void SetTukeyTaper(double transitionSizeInLambda, double maxUVInLambda);
  void SetTukeyInnerTaper(double transitionSizeInLambda, double minUVInLambda);
  void SetEdgeTaper(double sizeInLambda);
  void SetEdgeTukeyTaper(double transitionSizeInLambda, double edgeSizeInLambda);

  void SetAllValues(float newValue) { _grid.assign(_grid.size(), newValue); }
  void GetGrid(float* image) const;
  void Save(const std::string& filename) const;

  void RankFilter(double rankLimit, size_t windowSize);

  size_t Width() const { return _gridWidth; }
  size_t Height() const { return _gridHeight; }
  WeightMode GetWeightMode() const { return _weightMode; }

  void Serialize(aocommon::SerialOStream& stream) const;
  void Unserialize(aocommon::SerialIStream& stream);

  /**
   * The conversion from u,v to pixel indices x,y takes into account that the v axis is folded back,
   * so that only half the values need to be stored. It is consistent with @ref XyToUv().
   *
   * It is public only to allow testing.
   */
  std::pair<int, int> UvToXy(double u, double v) const {
    if (v < 0) {
      u = -u;
      v = -v;
    }
    return {static_cast<int>(std::floor(u * _gridWidth * _pixelScaleX + _gridWidth * 0.5 + 0.5)),
            static_cast<int>(std::floor(v * _gridHeight * _pixelScaleY))};
  }

  std::pair<double, double> XyToUv(int x, int y) const {
    if (y < 0) {
      x = -x;
      y = -y;
    }

    return {static_cast<double>(x - static_cast<int>(_gridWidth / 2)) /
                static_cast<double>(_gridWidth * _pixelScaleX),
            // Because v is folded, this axis is different: return the geometric centre of the y-bin
            (static_cast<double>(y) + 0.5) / static_cast<double>(_gridHeight * _pixelScaleY)};
  }

 private:
  // Grids the weights of all rows of the reader. NumPolarizations is the number of polarizations
  // as a compile-time constant, or zero to use num_polarizations.
  template <size_t NumPolarizations>
  void GridRows(MSReader& reader, const aocommon::MultiBandData& bands, size_t num_polarizations);

  bool isWithinLimits(int x, int y) const {
    assert(y >= 0);  // uvToXY never returns negative y values.
    return x >= 0 && x < int(_gridWidth) && y < int(_gridHeight / 2);
  }

  float sampleGridValue(double u, double v) const {
    const auto [x, y] = UvToXy(u, v);
    if (isWithinLimits(x, y))
      return _grid[static_cast<size_t>(x) + static_cast<size_t>(y) * _gridWidth];
    else {
      return 0.0;
    }
  }

  float windowMean(size_t x, size_t y, size_t windowSize);

  /**
   * Returns Tukey tapering function. This function is
   * 0 when x=0 and 1 when x=n.
   */
  double tukeyFrom0ToN(double x, double n) { return 0.5 * (1.0 + std::cos((M_PI / n) * (x - n))); }

  template <typename T>
  static T frequencyToWavelength(const T frequency) {
    return aocommon::kSpeedOfLight / frequency;
  }
  WeightMode _weightMode = WeightMode(WeightClass::Uniform);
  std::size_t _gridWidth = 0;
  std::size_t _gridHeight = 0;
  double _pixelScaleX = 0.0;
  double _pixelScaleY = 0.0;

  std::vector<float> _grid;
  double _totalSum = 0.0;
  bool _isGriddingFinished = false;
  bool _weightsAsTaper = false;
};

}  // namespace wsclean

#endif
