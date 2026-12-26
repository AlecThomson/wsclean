#ifndef WSCLEAN_WGRIDDER_H_
#define WSCLEAN_WGRIDDER_H_

#include <algorithm>

#include "visibilitycallback.h"
#include "wgridderbase.h"

namespace wsclean {
/**
 * VisibilityCallbackBuffer implements a virtual buffer replacement to the
 * `cmav` that would ordinarily be used to pass visibility data into DUCC.
 *
 * Ordinarily the `cmav` that DUCC takes would contain visibilities with facet
 * solutions pre-applied.
 * With VisibilityCallbackBuffer we instead hold in memory a buffer that does
 * not have facet solutions applied.
 * When DUCC requests from the buffer a specific visibility for a specific facet
 * the facet solution is applied "on the fly" and the required value returned.
 * Some internal caching is applied at the row level to help a bit with
 * efficiency.
 */
template <typename TVisibility, typename TInfo = ducc0::detail_mav::mav_info<1>>
class VisibilityCallbackBuffer : public TInfo {
 public:
  VisibilityCallbackBuffer(size_t n_visibilities, const VisibilityCallbackData &data,
                           VisibilityCallbackFunction *visibility_callback)
      : TInfo({n_visibilities}), data_(data), visibility_callback_(visibility_callback) {}

  template <typename Index>
  const TVisibility raw(Index index) const {
    return visibility_callback_(index, data_);
  }
  template <typename... Params>
  const TVisibility operator()(Params... params) const {
    return raw(TInfo::idx(params...));
  }

  // Turn all prefetch operations inside DUCC into null ops
  // As we return by value and are not a persistent buffer prefetching doesn't
  // make sense in this context
  template <typename Index>
  void prefetch_r(Index) const {}
  template <typename Index>
  void prefetch_w(Index) const {}
  template <typename... Params>
  void prefetch_r(Params...) const {}

 private:
  // The callback gets all data of the chunk as one reference, which is
  // cheaper than passing each item as a separate argument for every
  // visibility.
  const VisibilityCallbackData &data_;
  VisibilityCallbackFunction *visibility_callback_;
};

/* Memory usage of this gridder is:
   between calls:
     width*height*4  between calls (dirty image buffer)
   during gridding/degridding calls:
     width*height*(
       4      +    (dirty image buffer)
       8*2*2  +    (padded complex uv grid)
       8*2*2  )    (second uv grid used during FFT, not really necessary)
     + nvis_unflagged*8 (index arrays, rough guess)
*/
template <typename NumT>
class WGridder final : public WGridderBase {
 private:
  static constexpr double sigma_min = 1.1;
  static constexpr double sigma_max = 2.0;
  size_t width_;
  size_t height_;
  size_t trimmed_width_;
  size_t trimmed_height_;
  size_t n_threads_;
  double pixel_size_x_;
  double pixel_size_y_;
  double l_shift_;
  double m_shift_;
  double epsilon_;
  std::vector<NumT> image_;
  size_t verbosity_;

 public:
  /** Construct a new gridder with given settings.
   * @param epsilon The requested accuracy of the gridding process.
   *   Affects the support of the employed kernel. Useful values
   *   range between 1e-2 and 1e-6 (for single-precision visibilities).
   * @param verbosity The amount of diagnostic output printed
   *   0: no output
   *   1: print short overview for every inversion/prediction
   *   2: print information for every processed w-plane
   */
  WGridder(size_t width, size_t height, size_t trimmed_width, size_t trimmed_height,
           double pixel_size_x, double pixel_size_y, double l_shift, double m_shift,
           size_t n_threads, double epsilon = 1e-4, size_t verbosity = 0);

  WGridder(const WGridder &) = delete;
  WGridder &operator=(const WGridder &) = delete;

  /**
   * @return The constant base memory usage of the object in bytes
   */
  size_t ConstantMemoryUsage() const override;
  /**
   * @return Additional memory required per gridded visibility in bytes.
   */
  size_t PerVisibilityMemoryUsage() const override;

  /**
   * Initialize a new inversion gridding pass. This just
   * intializes the accumulated dirty image with zero.
   */
  void InitializeInversion() override;

  /** Add more data to the current inversion operation.
   * The visibilities will be gridded, and the dirty image
   * will be updated accordingly.
   * visibilities with value 0 will be skipped entirely.
   * @param uvws pointer to n_rows*3 doubles containing UVW in m.
   *        U(row) := uvws[3*row  ]
   *        V(row) := uvws[3*row+1]
   *        W(row) := uvws[3*row+2]
   * @param visibilities pointer to nrow*n_channels complex<float> containing
   * weighted and corrected visibilities: visibility(row, chan) :=
   * vis[row*n_channels + chan]
   */
  void AddInversionData(size_t n_rows, size_t n_channels, const double *uvws,
                        const double *frequencies,
                        const std::complex<float> *visibilities) override;

  void AddIrregularInversionData(std::span<const size_t> band_ids,
                                 std::span<const size_t> n_channels_per_band,
                                 std::span<const double> frequencies, std::span<const double> uvw,
                                 std::span<const std::complex<float>> visibilities) override;

  /** Equivalent to @ref AddInversionData() but without facet solutions
   * pre-applied and with additional paramaters to allow the creation of a
   * callback that can apply solutions "on the fly" as required
   *
   * It is expected that corrections have already been summed via @ref
   * ApplyCorrections<ModifierBehaviour::kSum>()
   *
   * @param n_polarizations The number of polarizations per visibility in @ref
   * visibilities
   * @param antennas Pointer to n_rows `std::pair<size_t, size_t>` containing
   * the antenna pair for each row of visibilities.
   * @param uvws Pointer to n_rows*3 doubles containing UVW in meters.
   *        U(row) := uvws[3*row  ]
   *        V(row) := uvws[3*row+1]
   *        W(row) := uvws[3*row+2]
   * @param frequencies Pointer to n_channels doubles containing channel
   * frequencies
   * @param visibilities Pointer to n_rows*n_channels*n_polarizations
   * `complex<float>` containing weighted but uncorrected and not yet collapsed
   * visibilities: visibility(row, chan) := vis[row*n_chan + chan]
   * @param time_offsets Pointer to n_rows `size_t` containing the time offset
   * as calculated by @ref CacheParmResponse() for the corresponding visibility
   * row when applying @ref ApplyCorrections<ModifierBehaviour::kSum>()
   * on it For further explanation see @ref
   * VisibilityCallbackBuffer::time_offsets_
   * @param gridder Pointer to a gridder that can be called back into in order
   * to apply solutions
   */
  void AddInversionDataWithCorrectionCallback(GainMode mode, size_t n_polarizations, size_t n_rows,
                                              const double *uvws, const double *frequencies,
                                              VisibilityCallbackData &data) override;

  /**
   * Equivalent to @ref AddIrregularInversionData() but without facet
   * solutions pre-applied. The facet solutions are applied "on the fly"
   * through a callback, as in @ref AddInversionDataWithCorrectionCallback().
   *
   * @param n_channels_per_band Number of channels of every data descriptor,
   * indexed by data descriptor id.
   * @param row_lookup The lookup of these rows. It has to stay valid until
   * the gridding of this data has finished.
   * @param frequencies The concatenated channel frequencies of all bands, in
   * ascending data descriptor order.
   * @param data The data for the callback. Its fields for irregular data,
   * except the bands, are set by this function.
   */
  void AddIrregularInversionDataWithCorrectionCallback(GainMode mode, size_t n_polarizations,
                                                       std::span<const size_t> data_desc_ids,
                                                       std::span<const size_t> n_channels_per_band,
                                                       const RowLookup &row_lookup,
                                                       std::span<const double> frequencies,
                                                       std::span<const double> uvws,
                                                       VisibilityCallbackData &data) override;

  /**
   * Finalize inversion once all passes are performed.
   * @param multiplication_factor Apply this factor to all pixels. This can be
   * used to normalize the image for the weighting scheme.
   */
  void FinalizeImage(double multiplication_factor) override;

  /**
   * Get the untrimmed image result of inversion. This is an array of size width
   * x height, and can be indexed with [x + y*width]. It is allowed to change
   * this image, e.g. set the horizon to zero before saving to fits. This call
   * is only valid once @ref FinalizeImage() has been called.
   */
  std::vector<float> RealImage() override;

  /**
   * Initialize gridder for prediction and specify image to predict for.
   * @param image The (untrimmed) model image that is to be predicted for. This
   * is an array of width * height size, index by (x + width*y).
   */
  void InitializePrediction(const float *image_data) override;

  /** Predicts visibilities from the current dirty image.
   * FIXME: how do we indicate flagged visibilities that do not
   *        need to be computed? Some special value on input?
   * @param uvws pointer to n_rows*3 doubles containing UVW in m.
   *        U(row) := uvws[3*row  ]
   *        V(row) := uvws[3*row+1]
   *        W(row) := uvws[3*row+2]
   * @param visibilities pointer to nrow*n_channels complex<float> containing
   * weighted visibilities visibility(row, chan) := vis[row*n_channels + chan]
   */
  void PredictVisibilities(size_t n_rows, size_t n_channels, const double *uvws,
                           const double *frequencies,
                           std::complex<float> *visibilities) const override;

  void PredictIrregularVisibilities(std::span<const size_t> band_ids,
                                    std::span<const size_t> n_channels_per_band,
                                    std::span<const double> frequencies,
                                    std::span<const double> uvws,
                                    std::span<std::complex<float>> data) const override;

 private:
  /** Internal helper to handle the processing of
   * AddInversionData/AddInversionDataWithCorrectionCallback and their
   * irregular counterparts
   * @tparam TMs Container type for visibilities, must be derived from or
   * compatible with cmav interface
   * @param freq Buffer via which all frequencies for this inversion can be
   * accessed, indexing must be in ascending order. With several frequency
   * lists, their frequencies are concatenated.
   * @param ms Virtual or actual buffer via which all visibilities for this
   * inversion can be accessed, indexing must be in ascending order
   * @param freqlist_id The frequency list of every row, which is its data
   * descriptor id for irregular data.
   * @param freqlist_nfreqs The number of channels of every frequency list.
   */
  template <typename Tms>
  void AddInversionMs(size_t n_rows, const double *uvw, const ducc0::cmav<double, 1> &freq, Tms &ms,
                      const ducc0::cmav<size_t, 1> &freqlist_id,
                      const ducc0::cmav<size_t, 1> &freqlist_nfreqs);
  // For regular data, in which every row has the channels of freq.
  template <typename Tms>
  void AddInversionMs(size_t n_rows, const double *uvw, const ducc0::cmav<double, 1> &freq,
                      Tms &ms) {
    const auto freqlist_id = ducc0::cmav<size_t, 1>::build_uniform({n_rows}, 0);
    const auto freqlist_nfreqs = ducc0::cmav<size_t, 1>::build_uniform({1}, freq.shape(0));
    AddInversionMs(n_rows, uvw, freq, ms, freqlist_id, freqlist_nfreqs);
  }
  template <typename Tms>
  void AddInversionMsImplementation(size_t n_rows, const double *uvw,
                                    const ducc0::cmav<double, 1> &freq, Tms &ms,
                                    const ducc0::cmav<size_t, 1> &freqlist_id,
                                    const ducc0::cmav<size_t, 1> &freqlist_nfreqs) {
    ducc0::cmav<double, 2> uvw2(uvw, {n_rows, 3});
    ducc0::vmav<NumT, 2> tdirty({trimmed_width_, trimmed_height_});
    ducc0::cmav<float, 1> twgt(nullptr, {0});
    ducc0::cmav<std::uint8_t, 1> tmask(nullptr, {0});
    constexpr bool kDoWgridding = true;
    constexpr bool kFlipU = false;
    constexpr bool kFlipV = true;
    constexpr bool kFlipW = false;
    constexpr bool kDivideByN = false;
    constexpr bool kAllowNShift = true;
    ducc0::ms2dirty_bda<NumT, NumT>(
        uvw2, freqlist_id, freqlist_nfreqs, freq, ms, twgt, tmask, pixel_size_x_, pixel_size_y_,
        epsilon_, kDoWgridding, n_threads_, tdirty, verbosity_, kFlipU, kFlipV, kFlipW, kDivideByN,
        sigma_min, sigma_max, -l_shift_, -m_shift_, kAllowNShift);
    for (size_t i = 0; i < trimmed_width_ * trimmed_height_; ++i) image_[i] += tdirty.raw(i);
  }
};

// Prevent implicit instantiation of these templates as they are costly.
// Explicit instantiation is done instead, see:
// wgridder_double.cpp
// wgridder_float.cpp
extern template class WGridder<float>;
extern template class WGridder<double>;
extern template void WGridder<float>::AddInversionMs<VisibilityCallbackBuffer<std::complex<float>>>(
    size_t n_rows, const double *uvw, const ducc0::cmav<double, 1> &freq,
    VisibilityCallbackBuffer<std::complex<float>> &ms, const ducc0::cmav<size_t, 1> &freqlist_id,
    const ducc0::cmav<size_t, 1> &freqlist_nfreqs);
extern template void
WGridder<double>::AddInversionMs<VisibilityCallbackBuffer<std::complex<float>>>(
    size_t n_rows, const double *uvw, const ducc0::cmav<double, 1> &freq,
    VisibilityCallbackBuffer<std::complex<float>> &ms, const ducc0::cmav<size_t, 1> &freqlist_id,
    const ducc0::cmav<size_t, 1> &freqlist_nfreqs);

}  // namespace wsclean

/*
Usage scenario:

WGridder gridder(width, height, pixel_size_x, pixel_size_y,
n_threads, 1e-5);
// determine number of visibilities that can be gridded in one go, using
// gridder.memUsage() and information about available memory.
// Making the chunks as large as posssible will improve perfrmance.
// Making chunks compact in w will also help a lot.
gridder.InitializeInversion();
for (auto &chunk: chunks)
  gridder.AddInversionData(...)
auto res = gridder.RealImage();
*/

#endif  // WSCLEAN_WGRIDDER_H_
