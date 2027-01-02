#ifndef WSCLEAN_WGRIDDER_WGRIDRS_ATERM_GRIDDER_H_
#define WSCLEAN_WGRIDDER_WGRIDRS_ATERM_GRIDDER_H_

#include <array>
#include <cstddef>
#include <memory>
#include <vector>

#include <aocommon/banddata.h>
#include <aocommon/image.h>
#include <aocommon/uvector.h>

#include <wgridrs.hpp>

#include "../gridding/msgridder.h"
#include "../structures/resources.h"

namespace wsclean {

/**
 * Applies a-terms while gridding with the wgridrs library. It makes Stokes I
 * images from the diagonal instrumental visibilities, or images of all Stokes
 * parameters from all four of them.
 *
 * As with IDG, the Stokes I image has uniform noise. The images are the Stokes
 * parameters times the scalar beam of @ref AverageBeam, which is one at the
 * centre.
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

  std::vector<aocommon::Image> ResultImages() final { return std::move(result_); }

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
  bool IsFullStokes() const { return Polarization() == aocommon::Polarization::FullStokes; }
  size_t NImages() const { return IsFullStokes() ? 4 : 1; }
  size_t NCorrelations() const { return IsFullStokes() ? 4 : 2; }
  /// Reads the visibilities and weights of a row.
  void ReadRow(MSReader& reader, size_t n_antennas, InversionRow& row, float* weights,
               std::complex<float>* model, const bool* selection,
               const MSProvider::MetaData& metadata);
  void SetGeometry();
  template <typename NumT>
  void Grid(const Chunk& chunk, const std::vector<double>& frequencies);
  template <typename NumT>
  std::vector<std::complex<float>> Predict(const Chunk& chunk,
                                           const std::vector<double>& frequencies) const;
  template <typename NumT>
  wgridrs::Plan<NumT> MakePlan(const Chunk& chunk, const wgridrs::ATerms& a_terms,
                               const std::vector<double>& frequencies, const bool* mask) const;
  size_t MaxRowsInMemory(size_t n_channels) const;
  /// The weights of a pixel for all Stokes parameters.
  std::array<double, 10> MatrixOf(size_t index) const;

  const Resources resources_;
  wgridrs::Image geometry_;
  wgridrs::Options options_;
  /// Sums of the visibilities or model images, one after the other, with the y
  /// axis varying fastest.
  aocommon::UVector<double> images_;
  /// Sums of the weights of each pixel in the same order. There are ten images
  /// for all Stokes parameters, see wgridrs_weight_image_f32().
  aocommon::UVector<double> weights_;
  std::vector<aocommon::Image> result_;
  std::unique_ptr<AverageBeam> average_beam_;
};

}  // namespace wsclean

#endif  // WSCLEAN_WGRIDDER_WGRIDRS_ATERM_GRIDDER_H_
