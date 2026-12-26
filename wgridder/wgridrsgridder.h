#ifndef WSCLEAN_WGRIDDER_WGRIDRS_GRIDDER_H_
#define WSCLEAN_WGRIDDER_WGRIDRS_GRIDDER_H_

#include <complex>
#include <cstddef>
#include <span>
#include <vector>

#include <wgridrs.hpp>

#include "wgridderbase.h"

namespace wsclean {

/**
 * Does the same as @ref WGridder with the wgridrs library, on the CPU or a GPU.
 *
 * @tparam NumT Precision of the calculation, float or double.
 */
template <typename NumT>
class WgridrsGridder final : public WGridderBase {
 public:
  /**
   * @param epsilon The requested relative accuracy.
   * @param gpu Index of the GPU to use, or -1 for the CPU.
   */
  WgridrsGridder(size_t width, size_t height, size_t trimmed_width, size_t trimmed_height,
                 double pixel_size_x, double pixel_size_y, double l_shift, double m_shift,
                 size_t n_threads, double epsilon, int gpu);

  size_t ConstantMemoryUsage() const override;
  size_t PerVisibilityMemoryUsage() const override;

  void InitializeInversion() override;
  void AddInversionData(size_t n_rows, size_t n_channels, const double *uvws,
                        const double *frequencies,
                        const std::complex<float> *visibilities) override;
  void AddIrregularInversionData(std::span<const size_t> band_ids,
                                 std::span<const size_t> n_channels_per_band,
                                 std::span<const double> frequencies, std::span<const double> uvws,
                                 std::span<const std::complex<float>> visibilities) override;
  void AddInversionDataWithCorrectionCallback(GainMode mode, size_t n_polarizations, size_t n_rows,
                                              const double *uvws, const double *frequencies,
                                              VisibilityCallbackData &data) override;
  void AddIrregularInversionDataWithCorrectionCallback(GainMode mode, size_t n_polarizations,
                                                       std::span<const size_t> data_desc_ids,
                                                       std::span<const size_t> n_channels_per_band,
                                                       const RowLookup &row_lookup,
                                                       std::span<const double> frequencies,
                                                       std::span<const double> uvws,
                                                       VisibilityCallbackData &data) override;
  void FinalizeImage(double multiplication_factor) override;
  std::vector<float> RealImage() override;

  void InitializePrediction(const float *image_data) override;
  void PredictVisibilities(size_t n_rows, size_t n_channels, const double *uvws,
                           const double *frequencies,
                           std::complex<float> *visibilities) const override;
  void PredictIrregularVisibilities(std::span<const size_t> band_ids,
                                    std::span<const size_t> n_channels_per_band,
                                    std::span<const double> frequencies,
                                    std::span<const double> uvws,
                                    std::span<std::complex<float>> visibilities) const override;

 private:
  /// If @p mask is set, it must outlive the plan.
  wgridrs::Plan<NumT> MakePlan(wgridrs::Baselines baselines, const bool *mask = nullptr) const;
  void AddVisibilities(const wgridrs::Baselines &baselines, const std::complex<float> *visibilities,
                       size_t n_visibilities);
  void AddCorrectedVisibilities(const wgridrs::Baselines &baselines, GainMode mode,
                                size_t n_polarizations, const VisibilityCallbackData &data,
                                size_t n_visibilities);
  /// Calls function(trimmed_index, untrimmed_index) for every trimmed pixel.
  template <typename Function>
  void ForEachPixel(Function function) const;

  size_t width_;
  size_t height_;
  wgridrs::Image geometry_;
  wgridrs::Options options_;
  /// Trimmed image, with the y axis varying fastest.
  std::vector<NumT> image_;
};

}  // namespace wsclean

#endif  // WSCLEAN_WGRIDDER_WGRIDRS_GRIDDER_H_
