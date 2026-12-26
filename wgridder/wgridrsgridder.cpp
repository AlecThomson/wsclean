#include "wgridrsgridder.h"

#include <algorithm>
#include <memory>

#include "visibilitycallback.h"

namespace wsclean {
namespace {

wgridrs::Baselines RegularBaselines(size_t n_rows, size_t n_channels, const double *uvws,
                                    const double *frequencies) {
  return {std::span(uvws, n_rows * 3), std::span(frequencies, n_channels)};
}

/**
 * Finds the visibilities that are not zero in any polarization. Visibilities
 * that are flagged or that do not fit on the uv grid of the image are zero, and
 * may need many more w-planes than the others.
 */
std::unique_ptr<bool[]> MakeMask(const std::complex<float> *visibilities, size_t n_visibilities,
                                 size_t n_polarizations) {
  std::unique_ptr<bool[]> mask = std::make_unique<bool[]>(n_visibilities);
  for (size_t i = 0; i != n_visibilities; ++i) {
    const std::complex<float> *visibility = visibilities + i * n_polarizations;
    mask[i] = std::any_of(visibility, visibility + n_polarizations,
                          [](std::complex<float> value) { return value != 0.0f; });
  }
  return mask;
}

}  // namespace

// The centre is (-l_shift, m_shift), because v is flipped, see MakePlan(). In
// DUCC, this flips the centre as well.
template <typename NumT>
WgridrsGridder<NumT>::WgridrsGridder(size_t width, size_t height, size_t trimmed_width,
                                     size_t trimmed_height, double pixel_size_x,
                                     double pixel_size_y, double l_shift, double m_shift,
                                     size_t n_threads, double epsilon, int gpu)
    : width_(width),
      height_(height),
      geometry_({trimmed_width, trimmed_height}, {pixel_size_x, pixel_size_y},
                {-l_shift, m_shift}) {
  options_.epsilon = epsilon;
  options_.threads = n_threads;
  options_.gpu = gpu;
}

template <typename NumT>
size_t WgridrsGridder<NumT>::ConstantMemoryUsage() const {
  // The image of all visibilities so far, and that of the next ones.
  const size_t images = 2 * geometry_.size[0] * geometry_.size[1] * sizeof(NumT);
  return wgridrs::memory<NumT>(geometry_, options_).fixed + images;
}

template <typename NumT>
size_t WgridrsGridder<NumT>::PerVisibilityMemoryUsage() const {
  return wgridrs::memory<NumT>(geometry_, options_).per_visibility + sizeof(bool);
}

template <typename NumT>
wgridrs::Plan<NumT> WgridrsGridder<NumT>::MakePlan(wgridrs::Baselines baselines,
                                                   const bool *mask) const {
  baselines.flip[1] = true;
  wgridrs::Options options = options_;
  options.mask = mask;
  return wgridrs::plan<NumT>(baselines, geometry_, options);
}

template <typename NumT>
void WgridrsGridder<NumT>::InitializeInversion() {
  image_.assign(geometry_.size[0] * geometry_.size[1], 0);
}

template <typename NumT>
void WgridrsGridder<NumT>::AddVisibilities(const wgridrs::Baselines &baselines,
                                           const std::complex<float> *visibilities,
                                           size_t n_visibilities) {
  const std::unique_ptr<bool[]> mask = MakeMask(visibilities, n_visibilities, 1);
  std::vector<NumT> image(image_.size());
  wgridrs::grid(MakePlan(baselines, mask.get()), visibilities, image.data());
  for (size_t i = 0; i != image.size(); ++i) image_[i] += image[i];
}

template <typename NumT>
void WgridrsGridder<NumT>::AddCorrectedVisibilities(const wgridrs::Baselines &baselines,
                                                    GainMode mode, size_t n_polarizations,
                                                    const VisibilityCallbackData &data,
                                                    size_t n_visibilities) {
  VisibilityCallbackFunction *callback = SelectVisibilityCallback(mode, n_polarizations, data);
  const auto read = [&](const wgridrs::Run &run, std::complex<NumT> *visibilities) {
    for (size_t i = 0; i != run.count; ++i) visibilities[i] = callback(run.index + i, data);
  };
  // The corrections are linear, so what is zero stays zero.
  const std::unique_ptr<bool[]> mask = MakeMask(data.visibilities, n_visibilities, n_polarizations);
  std::vector<NumT> image(image_.size());
  wgridrs::grid_from(MakePlan(baselines, mask.get()), read, image.data());
  for (size_t i = 0; i != image.size(); ++i) image_[i] += image[i];
}

template <typename NumT>
void WgridrsGridder<NumT>::AddInversionData(size_t n_rows, size_t n_channels, const double *uvws,
                                            const double *frequencies,
                                            const std::complex<float> *visibilities) {
  AddVisibilities(RegularBaselines(n_rows, n_channels, uvws, frequencies), visibilities,
                  n_rows * n_channels);
}

template <typename NumT>
void WgridrsGridder<NumT>::AddIrregularInversionData(
    std::span<const size_t> band_ids, std::span<const size_t> n_channels_per_band,
    std::span<const double> frequencies, std::span<const double> uvws,
    std::span<const std::complex<float>> visibilities) {
  AddVisibilities({uvws, frequencies, band_ids, n_channels_per_band}, visibilities.data(),
                  visibilities.size());
}

template <typename NumT>
void WgridrsGridder<NumT>::AddInversionDataWithCorrectionCallback(GainMode mode,
                                                                  size_t n_polarizations,
                                                                  size_t n_rows, const double *uvws,
                                                                  const double *frequencies,
                                                                  VisibilityCallbackData &data) {
  AddCorrectedVisibilities(RegularBaselines(n_rows, data.n_channels, uvws, frequencies), mode,
                           n_polarizations, data, n_rows * data.n_channels);
}

template <typename NumT>
void WgridrsGridder<NumT>::AddIrregularInversionDataWithCorrectionCallback(
    GainMode mode, size_t n_polarizations, std::span<const size_t> data_desc_ids,
    std::span<const size_t> n_channels_per_band, const RowLookup &row_lookup,
    std::span<const double> frequencies, std::span<const double> uvws,
    VisibilityCallbackData &data) {
  data.data_desc_ids = data_desc_ids;
  data.n_channels_per_band = n_channels_per_band;
  data.row_lookup = &row_lookup;
  AddCorrectedVisibilities({uvws, frequencies, data_desc_ids, n_channels_per_band}, mode,
                           n_polarizations, data, row_lookup.RowOffset(row_lookup.NRows()));
}

template <typename NumT>
void WgridrsGridder<NumT>::FinalizeImage(double multiplication_factor) {
  for (NumT &pixel : image_) pixel *= multiplication_factor;
}

template <typename NumT>
template <typename Function>
void WgridrsGridder<NumT>::ForEachPixel(Function function) const {
  const auto [trimmed_width, trimmed_height] = geometry_.size;
  const size_t left = (width_ - trimmed_width) / 2;
  const size_t top = (height_ - trimmed_height) / 2;
  for (size_t x = 0; x != trimmed_width; ++x) {
    for (size_t y = 0; y != trimmed_height; ++y) {
      function(x * trimmed_height + y, x + left + (y + top) * width_);
    }
  }
}

template <typename NumT>
std::vector<float> WgridrsGridder<NumT>::RealImage() {
  std::vector<float> image(width_ * height_, 0.0f);
  ForEachPixel([&](size_t trimmed, size_t untrimmed) { image[untrimmed] = image_[trimmed]; });
  return image;
}

template <typename NumT>
void WgridrsGridder<NumT>::InitializePrediction(const float *image_data) {
  image_.resize(geometry_.size[0] * geometry_.size[1]);
  ForEachPixel([&](size_t trimmed, size_t untrimmed) { image_[trimmed] = image_data[untrimmed]; });
}

template <typename NumT>
void WgridrsGridder<NumT>::PredictVisibilities(size_t n_rows, size_t n_channels, const double *uvws,
                                               const double *frequencies,
                                               std::complex<float> *visibilities) const {
  wgridrs::degrid(MakePlan(RegularBaselines(n_rows, n_channels, uvws, frequencies)), image_.data(),
                  visibilities);
}

template <typename NumT>
void WgridrsGridder<NumT>::PredictIrregularVisibilities(
    std::span<const size_t> band_ids, std::span<const size_t> n_channels_per_band,
    std::span<const double> frequencies, std::span<const double> uvws,
    std::span<std::complex<float>> visibilities) const {
  wgridrs::degrid(MakePlan({uvws, frequencies, band_ids, n_channels_per_band}), image_.data(),
                  visibilities.data());
}

template class WgridrsGridder<float>;
template class WgridrsGridder<double>;

}  // namespace wsclean
