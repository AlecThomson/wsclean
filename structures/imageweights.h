#ifndef IMAGE_WEIGHTS_H
#define IMAGE_WEIGHTS_H

#include <cassert>
#include <cstddef>
#include <complex>
#include <vector>

#include <aocommon/io/serialstreamfwd.h>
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
    return static_cast<size_t>(sizeof(double) * (image_width / super_weight) *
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
  ImageWeights();

  explicit ImageWeights(const ImageWeightsLayout& layout)
      : ImageWeights(layout.weight_mode, layout.image_width, layout.image_height,
                     layout.pixel_scale_x, layout.pixel_scale_y, layout.weights_as_taper,
                     layout.weight_mode.SuperWeight()) {}

  ImageWeights(const WeightMode& weightMode, size_t imageWidth, size_t imageHeight,
               double pixelScaleX, double pixelScaleY, bool weightsAsTaper, double superWeight);

  ImageWeights(const ImageWeights&) = delete;
  ImageWeights& operator=(const ImageWeights&) = delete;

  double GetWeight(double u, double v) const { return sampleGridValue(u, v); }

  void Grid(MSProvider& ms);
  void Grid(double u, double v, double weight) {
    int x, y;
    uvToXY(u, v, x, y);

    if (isWithinLimits(x, y)) {
      _grid[size_t(x) + size_t(y) * _imageWidth] += weight;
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

  void SetAllValues(double newValue) { _grid.assign(_grid.size(), newValue); }
  void GetGrid(double* image) const;
  void Save(const std::string& filename) const;

  void RankFilter(double rankLimit, size_t windowSize);

  size_t Width() const { return _imageWidth; }
  size_t Height() const { return _imageHeight; }
  WeightMode GetWeightMode() const { return _weightMode; }

  void Serialize(aocommon::SerialOStream& stream) const;
  void Unserialize(aocommon::SerialIStream& stream);

 private:
  // Grids the weights of all rows of the reader. NumPolarizations is the number of polarizations
  // as a compile-time constant, or zero to use num_polarizations.
  template <size_t NumPolarizations>
  void GridRows(MSReader& reader, const aocommon::MultiBandData& bands, size_t num_polarizations);

  void uvToXY(double u, double v, int& x, int& y) const {
    if (v < 0.0) {
      u = -u;
      v = -v;
    }
    x = int(floor(u * _imageWidth * _pixelScaleX + _imageWidth / 2));
    y = int(floor(v * _imageHeight * _pixelScaleY));
  }

  void xyToUV(int x, int y, double& u, double& v) const {
    if (y < 0) {
      x = -x;
      y = -y;
    }

    u = double(x - int(_imageWidth / 2)) / double(_imageWidth * _pixelScaleX);
    v = double(y) / double(_imageHeight * _pixelScaleY);
  }

  bool isWithinLimits(int x, int y) const {
    assert(y >= 0);  // uvToXY never returns negative y values.
    return x >= 0 && x < int(_imageWidth) && y < int(_imageHeight / 2);
  }

  double sampleGridValue(double u, double v) const {
    int x, y;
    uvToXY(u, v, x, y);
    if (isWithinLimits(x, y))
      return _grid[size_t(x) + size_t(y) * _imageWidth];
    else {
      return 0.0;
    }
  }

  double windowMean(size_t x, size_t y, size_t windowSize);

  /**
   * Returns Tukey tapering function. This function is
   * 0 when x=0 and 1 when x=n.
   */
  double tukeyFrom0ToN(double x, double n) { return 0.5 * (1.0 + cos((M_PI / n) * (x - n))); }

  template <typename T>
  static T frequencyToWavelength(const T frequency) {
    return speedOfLight() / frequency;
  }
  static long double speedOfLight() { return 299792458.0L; }
  WeightMode _weightMode;
  std::size_t _imageWidth, _imageHeight;
  double _pixelScaleX, _pixelScaleY;

  std::vector<double> _grid;
  double _totalSum;
  bool _isGriddingFinished, _weightsAsTaper;
};

}  // namespace wsclean

#endif
