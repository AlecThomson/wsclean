#ifndef WSCLEAN_WGRIDDER_WGRIDRS_ATERM_GRIDDER_H_
#define WSCLEAN_WGRIDDER_WGRIDRS_ATERM_GRIDDER_H_

#include <cstddef>
#include <memory>
#include <vector>

#include <aocommon/banddata.h>
#include <aocommon/image.h>

#include <wgridrs.hpp>

#include "../gridding/msgridder.h"
#include "../structures/resources.h"

namespace wsclean {

/**
 * Applies a-terms while gridding with the wgridrs library. It makes Stokes I
 * images from the diagonal instrumental visibilities.
 *
 * As with IDG, the images have uniform noise. They are the intensity times the
 * scalar beam of @ref AverageBeam, which is one at the centre.
 */
class WgridrsATermGridder final : public MsGridder {
 public:
  WgridrsATermGridder(const Settings& settings, const Resources& resources,
                      MsProviderCollection& ms_provider_collection);
  ~WgridrsATermGridder() final;

  void StartInversion() final;
  size_t GridMeasurementSet(const MsProviderCollection::MsData& ms_data) final;
  void FinishInversion() final;

  void StartPredict(std::vector<aocommon::Image>&& images) final;
  size_t PredictMeasurementSet(const MsProviderCollection::MsData& ms_data) final;
  void FinishPredict() final {}

  std::vector<aocommon::Image> ResultImages() final { return {std::move(result_)}; }

  void SetAverageBeam(std::unique_ptr<AverageBeam> average_beam) final;
  std::unique_ptr<AverageBeam> ReleaseAverageBeam() final;

  size_t GetSuggestedWGridSize() const final { return 1; }

 private:
  /// Rows to process at once, with the a-terms that they need.
  struct Chunk;
  /// Evaluates the a-terms of a measurement set.
  class ATermSets;

  /// Largest distance on the uv-plane over which the a-terms spread a
  /// visibility, in wavelengths.
  double ATermExtent(const MsProviderCollection::MsData& ms_data,
                     const aocommon::BandData& band) const;
  template <typename NumT>
  void Grid(const Chunk& chunk, const std::vector<double>& frequencies);
  template <typename NumT>
  std::vector<std::complex<float>> Predict(const Chunk& chunk,
                                           const std::vector<double>& frequencies) const;
  template <typename NumT>
  wgridrs::Plan<NumT> MakePlan(const Chunk& chunk, const wgridrs::ATerms& a_terms,
                               const std::vector<double>& frequencies, const bool* mask) const;
  size_t MaxRowsInMemory(size_t n_channels) const;

  const Resources resources_;
  wgridrs::Image geometry_;
  wgridrs::Options options_;
  /// Sum of the visibilities or model image, with the y axis varying fastest.
  std::vector<double> image_;
  /// Sum of the weights of each pixel, with the y axis varying fastest.
  std::vector<double> weights_;
  aocommon::Image result_;
  std::unique_ptr<AverageBeam> average_beam_;
};

}  // namespace wsclean

#endif  // WSCLEAN_WGRIDDER_WGRIDRS_ATERM_GRIDDER_H_
