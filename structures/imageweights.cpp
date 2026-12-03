#include "imageweights.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <cassert>
#include <cstring>

#include <aocommon/banddata.h>
#include <aocommon/logger.h>
#include <aocommon/system.h>
#include <aocommon/fits/fitswriter.h>
#include <aocommon/io/serialostream.h>
#include <aocommon/io/serialistream.h>
#include <aocommon/multibanddata.h>
#include <aocommon/units/angle.h>
#include <aocommon/uvector.h>

#include <schaapcommon/threading/staticfor.h>

#include "../msproviders/msprovider.h"
#include "../msproviders/msreaders/msreader.h"

namespace wsclean {

namespace {

// The rectangle of grid cells that hold weights. It spans the columns x_begin to x_end and the rows
// 0 to y_end, and it is empty when no cell holds a weight.
struct WeightedCellRange {
  size_t x_begin = 0;
  size_t x_end = 0;
  size_t y_end = 0;
};

WeightedCellRange GetWeightedCellBoundingBox(const std::vector<float>& grid, size_t width,
                                             size_t height) {
  // x_begin starts past the last column, so that the first weighted cell sets it.
  WeightedCellRange range{width, 0, 0};
  for (size_t y = 0; y != height; ++y) {
    const float* row = &grid[y * width];
    for (size_t x = 0; x != width; ++x) {
      if (row[x] != 0.0) {
        range.x_begin = std::min(range.x_begin, x);
        range.x_end = std::max(range.x_end, x + 1);
        range.y_end = y + 1;
      }
    }
  }
  // Without weights x_begin would still be past x_end.
  if (range.y_end == 0) return WeightedCellRange();
  return range;
}

}  // namespace

ImageWeights::ImageWeights(const WeightMode& weightMode, size_t imageWidth, size_t imageHeight,
                           double pixelScaleX, double pixelScaleY, bool weightsAsTaper,
                           double superWeight)
    : _weightMode(weightMode),
      _gridWidth(std::round(static_cast<double>(imageWidth) / superWeight)),
      _gridHeight(std::round(static_cast<double>(imageHeight) / superWeight)),
      _pixelScaleX(pixelScaleX),
      _pixelScaleY(pixelScaleY),
      _weightsAsTaper(weightsAsTaper) {
  if (_gridWidth % 2 != 0) ++_gridWidth;
  if (_gridHeight % 2 != 0) ++_gridHeight;
  _grid.assign(_gridWidth * _gridHeight / 2, 0.0);
}

void ImageWeightsLayout::Serialize(aocommon::SerialOStream& stream) const {
  weight_mode.Serialize(stream);
  stream.UInt64(image_width)
      .UInt64(image_height)
      .Double(pixel_scale_x)
      .Double(pixel_scale_y)
      .Bool(weights_as_taper);
}

void ImageWeightsLayout::Unserialize(aocommon::SerialIStream& stream) {
  weight_mode.Unserialize(stream);
  stream.UInt64(image_width)
      .UInt64(image_height)
      .Double(pixel_scale_x)
      .Double(pixel_scale_y)
      .Bool(weights_as_taper);
}

void ImageWeights::Serialize(aocommon::SerialOStream& stream) const {
  _weightMode.Serialize(stream);
  stream.UInt64(_gridWidth).UInt64(_gridHeight).Double(_pixelScaleX).Double(_pixelScaleY);

  // Only the rectangle of cells that hold weights is sent. The grid covers every uv distance that
  // the pixel size of the image can sample, but the data only reaches as far as the longest
  // baseline, which is often much shorter. The cells beyond it stay zero.
  const WeightedCellRange range = GetWeightedCellBoundingBox(_grid, _gridWidth, _gridHeight / 2);
  stream.UInt64(range.x_begin).UInt64(range.x_end).UInt64(range.y_end);
  const size_t row_size = (range.x_end - range.x_begin) * sizeof(float);
  for (size_t y = 0; y != range.y_end; ++y) {
    std::memcpy(stream.Chunk(row_size), &_grid[range.x_begin + y * _gridWidth], row_size);
  }

  stream.Double(_totalSum).Bool(_isGriddingFinished).Bool(_weightsAsTaper);
}

void ImageWeights::Unserialize(aocommon::SerialIStream& stream) {
  _weightMode.Unserialize(stream);
  stream.UInt64(_gridWidth).UInt64(_gridHeight).Double(_pixelScaleX).Double(_pixelScaleY);

  _grid.assign(_gridWidth * _gridHeight / 2, 0.0);
  const size_t x_begin = stream.UInt64();
  const size_t x_end = stream.UInt64();
  const size_t y_end = stream.UInt64();
  const size_t row_size = (x_end - x_begin) * sizeof(float);
  for (size_t y = 0; y != y_end; ++y) {
    std::memcpy(&_grid[x_begin + y * _gridWidth], stream.Chunk(row_size), row_size);
  }

  stream.Double(_totalSum).Bool(_isGriddingFinished).Bool(_weightsAsTaper);
}

template <size_t NumPolarizations>
void ImageWeights::GridRows(MSReader& reader, const aocommon::MultiBandData& bands,
                            size_t num_polarizations) {
  if constexpr (NumPolarizations != 0) num_polarizations = NumPolarizations;
  // Dividing by these gives the same uv coordinates as dividing by ChannelWavelength().
  std::vector<aocommon::UVector<double>> wavelengths(bands.HighestDataDescId() + 1);
  for (size_t data_desc_id : bands.DataDescIds()) {
    const aocommon::BandData& band = bands[data_desc_id];
    wavelengths[data_desc_id].resize(band.ChannelCount());
    for (size_t channel = 0; channel != band.ChannelCount(); ++channel) {
      wavelengths[data_desc_id][channel] = band.ChannelWavelength(channel);
    }
  }
  aocommon::UVector<float> weight_buffer(bands.MaxBandChannels() * num_polarizations);
  // Signed, because cells outside the grid are -1, and 64 bit, because x + y * width overflows an
  // int for padded images above about 65500 x 65500 pixels (the grid holds half the height).
  aocommon::UVector<int64_t> cell_buffer(bands.MaxBandChannels());
  const double width = _gridWidth;
  const double height = _gridHeight;
  const double half_width_and_half = _gridWidth / 2 + 0.5;
  const int64_t int_width = _gridWidth;
  const int64_t half_height = _gridHeight / 2;

  while (reader.CurrentRowAvailable()) {
    MSProvider::MetaData meta_data;
    reader.ReadMeta(meta_data);
    reader.ReadWeights(weight_buffer.data());
    if (_weightsAsTaper) {
      for (float& w : weight_buffer) {
        if (w != 0.0) w = 1.0;
      }
    }
    if (meta_data.v_in_m < 0.0) {
      meta_data.u_in_m = -meta_data.u_in_m;
      meta_data.v_in_m = -meta_data.v_in_m;
    }

    // The cells are calculated first and written separately, so that this loop vectorizes. It
    // calculates the same as uvToXY() and isWithinLimits(); cells outside the grid are -1.
    const aocommon::UVector<double>& row_wavelengths = wavelengths[meta_data.data_desc_id];
    const size_t num_channels = row_wavelengths.size();
    const double u_in_m = meta_data.u_in_m;
    const double v_in_m = meta_data.v_in_m;
    const double* wavelength = row_wavelengths.data();
    int64_t* cell = cell_buffer.data();
    for (size_t channel = 0; channel != num_channels; ++channel) {
      const double u = u_in_m / wavelength[channel];
      const double v = v_in_m / wavelength[channel];
      // Converted to int first, as uvToXY() does: with AVX2, GCC can only vectorise a conversion
      // from double to a 32 bit int, not to int64_t (that needs AVX-512).
      const int64_t x =
          static_cast<int>(std::floor(u * width * _pixelScaleX + half_width_and_half));
      const int64_t y = static_cast<int>(std::floor(v * height * _pixelScaleY));
      const bool is_inside = x >= 0 && x < int_width && y < half_height;
      cell[channel] = is_inside ? x + y * int_width : -1;
    }

    const float* weight = weight_buffer.data();
    for (size_t channel = 0; channel != num_channels; ++channel) {
      if (cell[channel] >= 0) {
        float& value = _grid[cell[channel]];
        for (size_t p = 0; p != num_polarizations; ++p) {
          value += weight[p];
          _totalSum += weight[p];
        }
      }
      weight += num_polarizations;
    }

    reader.NextInputRow();
  }
}

void ImageWeights::Grid(MSProvider& msProvider) {
  assert(!_isGriddingFinished);
  if (_weightMode.RequiresGridding()) {
    const size_t num_polarizations = msProvider.NPolarizations();
    const aocommon::MultiBandData& bands = msProvider.SelectedBands();
    std::unique_ptr<MSReader> reader = msProvider.MakeReader();
    switch (num_polarizations) {
      case 1:
        GridRows<1>(*reader, bands, num_polarizations);
        break;
      case 2:
        GridRows<2>(*reader, bands, num_polarizations);
        break;
      case 4:
        GridRows<4>(*reader, bands, num_polarizations);
        break;
      default:
        GridRows<0>(*reader, bands, num_polarizations);
        break;
    }
  }
}

void ImageWeights::Add(const std::vector<const ImageWeights*>& others) {
  assert(!_isGriddingFinished);
  for (const ImageWeights* other : others) {
    assert(!other->_isGriddingFinished && other->_grid.size() == _grid.size());
    _totalSum += other->_totalSum;
  }
  // Adds the grids block by block, so that each block stays in the cache. The sum is the same as
  // adding the grids one by one.
  constexpr size_t kBlockSize = 4096;
  schaapcommon::StaticFor<size_t> loop;
  loop.Run(0, (_grid.size() + kBlockSize - 1) / kBlockSize, [&](size_t start, size_t end) {
    for (size_t block = start; block != end; ++block) {
      const size_t block_end = std::min(_grid.size(), (block + 1) * kBlockSize);
      for (const ImageWeights* other : others) {
        for (size_t i = block * kBlockSize; i != block_end; ++i) _grid[i] += other->_grid[i];
      }
    }
  });
}

void ImageWeights::FinishGridding() {
  if (_isGriddingFinished) throw std::runtime_error("FinishGridding() called twice");
  _isGriddingFinished = true;

  switch (_weightMode.Class()) {
    case WeightClass::Briggs: {
      double avgW = 0.0;
      for (double val : _grid) avgW += val * val;
      avgW /= _totalSum;
      const double numeratorSqrt = 5.0 * std::exp((-M_LN10) * _weightMode.BriggsRobustness());
      const double sSq = numeratorSqrt * numeratorSqrt / avgW;
      for (float& val : _grid) {
        // Values without coverage are left to zero, because they would
        // otherwise affect the weight rank filter.
        if (val != 0.0) val = 1.0 / (1.0 + val * sSq);
      }
    } break;
    case WeightClass::Uniform: {
      for (float& val : _grid) {
        if (val != 0.0)
          val = 1.0 / val;
        else
          val = 0.0;
      }
    } break;
    case WeightClass::Natural: {
      for (float& val : _grid) {
        if (val != 0.0) val = 1.0;
      }
    } break;
  }
}

void ImageWeights::SetMinUVRange(double minUVInLambda) {
  const double minSq = minUVInLambda * minUVInLambda;
  int halfWidth = _gridWidth / 2;
  schaapcommon::StaticFor<size_t> loop;
  loop.Run(0, _gridHeight / 2, [&](size_t yStart, size_t yEnd) {
    auto iter = _grid.begin() + yStart * _gridWidth;
    for (size_t y = yStart; y != yEnd; ++y) {
      for (size_t x = 0; x != _gridWidth; ++x) {
        const int xi = static_cast<int>(x) - halfWidth;
        const double u = static_cast<double>(xi) / (_gridWidth * _pixelScaleX);
        const double v = (static_cast<double>(y) + 0.5) / (_gridHeight * _pixelScaleY);
        if (u * u + v * v < minSq) *iter = 0.0;
        ++iter;
      }
    }
  });
}

void ImageWeights::SetMaxUVRange(double maxUVInLambda) {
  const double maxSq = maxUVInLambda * maxUVInLambda;
  int halfWidth = _gridWidth / 2;
  schaapcommon::StaticFor<size_t> loop;
  loop.Run(0, _gridHeight / 2, [&](size_t yStart, size_t yEnd) {
    auto iter = _grid.begin() + yStart * _gridWidth;
    for (size_t y = yStart; y != yEnd; ++y) {
      for (size_t x = 0; x != _gridWidth; ++x) {
        int xi = int(x) - halfWidth;
        const double u = static_cast<double>(xi) / (_gridWidth * _pixelScaleX);
        const double v = (static_cast<double>(y) + 0.5) / (_gridHeight * _pixelScaleY);
        if (u * u + v * v > maxSq) *iter = 0.0;
        ++iter;
      }
    }
  });
}

void ImageWeights::SetTukeyTaper(double transitionSizeInLambda, double maxUVInLambda) {
  const double maxUVSq = maxUVInLambda * maxUVInLambda;
  const double transitionDistSq =
      (maxUVInLambda - transitionSizeInLambda) * (maxUVInLambda - transitionSizeInLambda);
  schaapcommon::StaticFor<size_t> loop;
  loop.Run(0, _gridHeight / 2, [&](size_t yStart, size_t yEnd) {
    auto iter = _grid.begin() + yStart * _gridWidth;
    for (size_t y = yStart; y != yEnd; ++y) {
      for (size_t x = 0; x != _gridWidth; ++x) {
        const auto [u, v] = XyToUv(x, y);
        const double distSq = u * u + v * v;
        if (distSq > maxUVSq)
          *iter = 0.0;
        else if (distSq > transitionDistSq) {
          *iter *= tukeyFrom0ToN(maxUVInLambda - sqrt(distSq), transitionSizeInLambda);
        }
        ++iter;
      }
    }
  });
}

void ImageWeights::SetTukeyInnerTaper(double transitionSizeInLambda, double minUVInLambda) {
  const double minUVSq = minUVInLambda * minUVInLambda;
  const double totalSizeSq =
      (minUVInLambda + transitionSizeInLambda) * (minUVInLambda + transitionSizeInLambda);
  schaapcommon::StaticFor<size_t> loop;
  loop.Run(0, _gridHeight / 2, [&](size_t yStart, size_t yEnd) {
    auto iter = _grid.begin() + yStart * _gridWidth;
    for (size_t y = yStart; y != yEnd; ++y) {
      for (size_t x = 0; x != _gridWidth; ++x) {
        const auto [u, v] = XyToUv(x, y);
        const double distSq = u * u + v * v;
        if (distSq < minUVSq)
          *iter = 0.0;
        else if (distSq < totalSizeSq) {
          *iter *= tukeyFrom0ToN(sqrt(distSq) - minUVInLambda, transitionSizeInLambda);
        }
        ++iter;
      }
    }
  });
}

void ImageWeights::SetEdgeTaper(double sizeInLambda) {
  const double maxU = (_gridWidth - static_cast<int>(_gridWidth / 2)) /
                      static_cast<double>(_gridWidth * _pixelScaleX);
  const double maxV =
      static_cast<double>(_gridHeight / 2) / static_cast<double>(_gridHeight * _pixelScaleY);
  schaapcommon::StaticFor<size_t> loop;
  loop.Run(0, _gridHeight / 2, [&](size_t yStart, size_t yEnd) {
    auto iter = _grid.begin() + yStart * _gridWidth;
    for (size_t y = yStart; y != yEnd; ++y) {
      for (size_t x = 0; x != _gridWidth; ++x) {
        const auto [u, v] = XyToUv(x, y);
        if (maxU - std::fabs(u) < sizeInLambda || maxV - std::fabs(v) < sizeInLambda) *iter = 0.0;
        ++iter;
      }
    }
  });
}

void ImageWeights::SetEdgeTukeyTaper(double transitionSizeInLambda, double edgeSizeInLambda) {
  const double maxU = (_gridWidth - static_cast<int>(_gridWidth / 2)) /
                      static_cast<double>(_gridWidth * _pixelScaleX);
  const double maxV =
      static_cast<double>(_gridHeight / 2) / static_cast<double>(_gridHeight * _pixelScaleY);
  const double totalSize = transitionSizeInLambda + edgeSizeInLambda;
  schaapcommon::StaticFor<size_t> loop;
  loop.Run(0, _gridHeight / 2, [&](size_t yStart, size_t yEnd) {
    auto iter = _grid.begin() + yStart * _gridWidth;
    for (size_t y = yStart; y != yEnd; ++y) {
      for (size_t x = 0; x != _gridWidth; ++x) {
        const auto [u, v] = XyToUv(x, y);
        const double uDist = maxU - std::fabs(u);
        const double vDist = maxV - std::fabs(v);
        if (uDist < edgeSizeInLambda || vDist < edgeSizeInLambda)
          *iter = 0.0;
        else if (uDist < totalSize || vDist < totalSize) {
          double ru = uDist - edgeSizeInLambda;
          double rv = vDist - edgeSizeInLambda;
          if (ru > transitionSizeInLambda) ru = transitionSizeInLambda;
          if (rv > transitionSizeInLambda) rv = transitionSizeInLambda;
          *iter *=
              tukeyFrom0ToN(ru, transitionSizeInLambda) * tukeyFrom0ToN(rv, transitionSizeInLambda);
        }
        ++iter;
      }
    }
  });
}

void ImageWeights::GetGrid(float* image) const {
  schaapcommon::StaticFor<size_t> loop;
  loop.Run(0, _gridHeight / 2, [&](size_t yStart, size_t yEnd) {
    const float* srcPtr = _grid.data() + (yStart * _gridWidth);
    for (size_t y = yStart; y != yEnd; ++y) {
      const size_t yUpper = _gridHeight / 2 - 1 - y;
      const size_t yLower = _gridHeight / 2 + y;
      float* upperRow = &image[yUpper * _gridWidth];
      float* lowerRow = &image[yLower * _gridWidth];
      for (size_t x = 0; x != _gridWidth; ++x) {
        upperRow[_gridWidth - x - 1] = *srcPtr;
        lowerRow[x] = *srcPtr;
        ++srcPtr;
      }
    }
  });
}

void ImageWeights::Save(const std::string& filename) const {
  aocommon::UVector<float> image(_gridWidth * _gridHeight);
  GetGrid(&image[0]);
  aocommon::FitsWriter writer;
  writer.SetIsUV(true);
  writer.SetImageDimensions(_gridWidth, _gridHeight, _pixelScaleX, _pixelScaleY);
  writer.Write(filename, image.data());
}

void ImageWeights::RankFilter(double rankLimit, size_t windowSize) {
  std::vector<float> newGrid(_grid);
  schaapcommon::StaticFor<size_t> loop;
  loop.Run(0, _gridHeight / 2, [&](size_t yStart, size_t yEnd) {
    for (size_t y = yStart; y != yEnd; ++y) {
      for (size_t x = 0; x != _gridWidth; ++x) {
        const double w = _grid[y * _gridWidth + x];
        if (w != 0.0) {
          const double mean = windowMean(x, y, windowSize);
          if (w > mean * rankLimit) newGrid[y * _gridWidth + x] = mean * rankLimit;
        }
      }
    }
  });
  _grid = newGrid;
}

void ImageWeights::SetGaussianTaper(double beamSize) {
  aocommon::Logger::Debug << "Applying " << aocommon::units::Angle::ToNiceString(beamSize)
                          << " Gaussian taper...\n";
  const double halfPowerUV = 1.0 / (beamSize * 2.0 * M_PI);
  const long double sigmaToHP = 2.0L * sqrtl(2.0L * logl(2.0L));
  double minusTwoSigmaSq = halfPowerUV * sigmaToHP;
  aocommon::Logger::Debug << "UV taper: " << minusTwoSigmaSq << '\n';
  minusTwoSigmaSq *= -2.0 * minusTwoSigmaSq;
  schaapcommon::StaticFor<size_t> loop;
  loop.Run(0, _gridHeight / 2, [&](size_t yStart, size_t yEnd) {
    for (size_t y = yStart; y != yEnd; ++y) {
      for (size_t x = 0; x != _gridWidth; ++x) {
        const float val = _grid[y * _gridWidth + x];
        if (val != 0.0) {
          const auto [u, v] = XyToUv(x, y);
          const double gaus = std::exp((u * u + v * v) / minusTwoSigmaSq);
          _grid[y * _gridWidth + x] = val * gaus;
        }
      }
    }
  });
}

float ImageWeights::windowMean(size_t x, size_t y, size_t windowSize) {
  const size_t d = windowSize / 2;
  size_t x1, y1, x2, y2;
  if (x <= d)
    x1 = 0;
  else
    x1 = x - d;

  if (y <= d)
    y1 = 0;
  else
    y1 = y - d;

  if (x + d >= _gridWidth)
    x2 = _gridWidth;
  else
    x2 = x + d;

  if (y + d >= _gridHeight / 2)
    y2 = _gridHeight / 2;
  else
    y2 = y + d;

  size_t windowCount = 0;
  float windowSum = 0.0;
  for (size_t yi = y1; yi < y2; ++yi) {
    for (size_t xi = x1; xi < x2; ++xi) {
      const float w = _grid[yi * _gridWidth + xi];
      if (w != 0.0) {
        ++windowCount;
        windowSum += w;
      }
    }
  }
  return windowSum / static_cast<float>(windowCount);
}

}  // namespace wsclean
