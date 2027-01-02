#ifndef WSCLEAN_GRIDDING_MS_GRIDDER_DATA_H_
#define WSCLEAN_GRIDDING_MS_GRIDDER_DATA_H_

#include "gridmode.h"

#include <algorithm>
#include <array>
#include <complex>

#include <aocommon/banddata.h>
#include <aocommon/image.h>
#include <aocommon/polarization.h>
#include <aocommon/imagecoordinates.h>

#include "../msproviders/msreaders/msreader.h"

#include "h5solutiondata.h"
#include "msprovidercollection.h"
#include "visibilitymodifier.h"
#include "visibilityweightingmode.h"

#include "../main/settings.h"

#include "../scheduling/jobscheduler.h"

#include <aocommon/uvector.h>

namespace wsclean {

enum class PsfMode {
  kNone,               // Not a psf, grid the visibilities in the MS
  kSingle,             // Grid generated visibilities for a point source at the centre of
                       // the main image
  kDirectionDependent  // Grid generated visibilities for a point source at the
                       // centre of the current facet
};

namespace internal {

template <size_t PolarizationCount>
inline void CollapseData(size_t n_channels, std::complex<float>* buffer,
                         [[maybe_unused]] aocommon::Polarization polarization) {
  if constexpr (PolarizationCount == 2) {
    for (size_t ch = 0; ch != n_channels; ++ch) {
      // Match the Stokes-I conversion from four correlations, which averages
      // the two parallel hands.
      buffer[ch] = (buffer[ch * PolarizationCount] +
                    buffer[(ch * PolarizationCount + (PolarizationCount - 1))]) *
                   0.5f;
    }
  } else if constexpr (PolarizationCount == 4) {
    for (size_t ch = 0; ch != n_channels; ++ch) {
      buffer[ch] =
          aocommon::polarization::ConvertFromLinear(buffer + ch * PolarizationCount, polarization);
    }
  } else
    throw std::runtime_error("Invalid polarization conversion");
}

template <size_t PolarizationCount>
inline void ExpandData(size_t n_channels, const std::complex<float>* input,
                       std::complex<float>* output,
                       [[maybe_unused]] aocommon::Polarization polarization) {
  if constexpr (PolarizationCount == 2) {
    for (size_t ch = 0; ch != n_channels; ++ch) {
      output[ch * 2] = input[ch];
      output[ch * 2 + 1] = input[ch];
    }
  } else if constexpr (PolarizationCount == 4) {
    for (size_t i = 0; i != n_channels; ++i) {
      const size_t ch = n_channels - 1 - i;
      aocommon::polarization::ConvertToLinear(input[ch], polarization, &output[ch * 4]);
    }
  } else
    throw std::runtime_error("Invalid polarization conversion");
}

inline void Average2CorrWeights(float* weights, size_t n_channels) {
  // For a Stokes I image from XX and YY. Stokes Q would otherwise leak into I by
  // (w_XX - w_YY) / (w_XX + w_YY). As below, a correlation without weight flags the visibility.
  for (size_t channel = 0; channel != n_channels; ++channel) {
    float* channel_weights = &weights[channel * 2];
    const bool all_weighted = channel_weights[0] != 0.0f && channel_weights[1] != 0.0f;
    const float mean_weight =
        all_weighted ? 0.5f * (channel_weights[0] + channel_weights[1]) : 0.0f;
    std::fill_n(channel_weights, 2, mean_weight);
  }
}

inline void Average4CorrWeights(float* weights, size_t n_channels) {
  // The average correction (see AverageCorrection::Add()) is accumulated with a single weight
  // per visibility, the mean of the four correlation weights (AverageVisibilityWeight()). The
  // full 4x4 correction can therefore only be undone correctly if the four correlations are
  // also weighted equally. Different XX and YY weights would otherwise leak Stokes I into Q
  // by (w_XX - w_YY) / (w_XX + w_YY). A correlation without weight flags the visibility.
  for (size_t channel = 0; channel != n_channels; ++channel) {
    float* channel_weights = &weights[channel * 4];
    const bool all_weighted = channel_weights[0] != 0.0f && channel_weights[1] != 0.0f &&
                              channel_weights[2] != 0.0f && channel_weights[3] != 0.0f;
    const float mean_weight = all_weighted ? 0.25f * (channel_weights[0] + channel_weights[1] +
                                                      channel_weights[2] + channel_weights[3])
                                           : 0.0f;
    std::fill_n(channel_weights, 4, mean_weight);
  }
}

}  // namespace internal

/**
 * MsGridder stores a collection of methods and data required for computing and
 * working with the data required for gridding a measurement set, including
 * Calculation of weights and applying corrections.
 *
 * Data stored in this class is generally specific to a single measurement set,
 * however some more general (used across multiple MS) data is also stored for
 * convenience where it is required by one of the methods supported.
 *
 * MsGridderData is usually used via @ref MsGridder. However when doing shared
 * reads, @ref MsGridderManager instead instantiates a single @ref MsGridderData
 * for multiple gridders, uses it to prepare a single data buffer for gridding
 * and then passes that buffer into the gridders.
 */
class MsGridderData {
 public:
  MsGridderData(const Settings& settings);
  virtual ~MsGridderData() = default;

  /* Copy all member variables relating to task data into another MsGridderData.
   * member variables not related to task data are left as is.
   */
  void CopyTaskData(MsGridderData& other, const H5SolutionData& solution_data,
                    MsProviderCollection::MsData& ms_data) {
    psf_mode_ = other.psf_mode_;
    main_image_dl_ = other.main_image_dl_;
    main_image_dm_ = other.main_image_dm_;
    facet_group_index_ = other.facet_group_index_;
    add_assign_model_ = other.add_assign_model_;
    is_facet_ = other.is_facet_;
    do_subtract_model_ = other.do_subtract_model_;
    polarization_ = other.polarization_;
    l_shift_ = other.l_shift_;
    m_shift_ = other.m_shift_;
    SetImageWeights(other.GetImageWeights());

    if (solution_data.HasData()) {
      visibility_modifier_.SetMSTimes(ms_data.original_ms_index, ms_data.unique_times);
      visibility_modifier_.SetH5Parm(solution_data.GetH5Parms(), solution_data.GetFirstSolutions(),
                                     solution_data.GetSecondSolutions(),
                                     solution_data.GetGainTypes());
    }
    // The facet direction, which sets the smearing direction, is not copied:
    // the facets smear the shared visibilities in the correction callback,
    // each for its own direction.
  }
  // Whether this gridder applies direction dependent corrections, the facet beam or facet
  // solutions, to its visibilities. It is false in single psf mode, where the psf is made without
  // corrections, even when the facet images do apply them.
  bool WillApplyCorrections() const {
    if (IsFacet() && GetPsfMode() != PsfMode::kSingle) {
#ifdef HAVE_EVERYBEAM
      const bool apply_beam = settings_.apply_facet_beam || settings_.grid_with_beam;
      if (apply_beam) return true;
#endif
      if (visibility_modifier_.HasH5Parm()) {
        return true;
      }
    }
    return false;
  }
  /**
   * Whether the psf visibilities of this gridder have to be rotated or smeared
   * per facet when gridding a buffer for shared reads, which the correction
   * callback does.
   */
  bool NeedsPsfCallback() const {
    return GetPsfMode() == PsfMode::kDirectionDependent || SmearsPsf();
  }
  /**
   * Whether this gridder smears its psf visibilities, which needs the
   * integration time of each row.
   */
  bool SmearsPsf() const {
    return GetPsfMode() != PsfMode::kNone && settings_.apply_time_frequency_smearing;
  }
  // Whether this gridder applies the facet beam to its visibilities. It is false in single psf
  // mode, where the psf is made without the beam, even when the facet images do apply it.
  bool WillApplyBeam() const {
#ifdef HAVE_EVERYBEAM
    if (IsFacet() && GetPsfMode() != PsfMode::kSingle) {
      return settings_.apply_facet_beam || settings_.grid_with_beam;
    }
#endif
    return false;
  }
  // Whether this gridder applies the facet solutions of an h5parm file to its visibilities. It is
  // false in single psf mode, where the psf is made without solutions, even when the facet images
  // do apply them.
  bool WillApplySolutions() const {
    return IsFacet() && GetPsfMode() != PsfMode::kSingle && visibility_modifier_.HasH5Parm();
  }
  /**
   * Applies the selected visibility modifier (selected by Mode)
   * solutions to the visibilities and computes the weight corresponding to the
   * combined effect.
   */
  template <GainMode Mode, size_t NParms>
  void LoadAndApplyCorrections(size_t n_antennas, std::complex<float>* visibility_row,
                               const aocommon::MultiBandData& bands, const float* weight_buffer,
                               const MSProvider::MetaData& metadata,
                               const float* average_correction_weights, const double* uvw,
                               double interval) {
    size_t time_offset = visibility_modifier_.GetTimeOffset(original_ms_index_);
    if (IsFacet() && GetPsfMode() != PsfMode::kSingle) {
      const bool apply_beam = settings_.apply_facet_beam || settings_.grid_with_beam;
      if (apply_beam) {
        LoadAndApplyCorrectionsDispatch1<Mode, NParms, true>(
            n_antennas, visibility_row, bands, weight_buffer, metadata, time_offset,
            average_correction_weights, uvw, interval);
      } else {
        LoadAndApplyCorrectionsDispatch1<Mode, NParms, false>(
            n_antennas, visibility_row, bands, weight_buffer, metadata, time_offset,
            average_correction_weights, uvw, interval);
      }
    }
    visibility_modifier_.SetTimeOffset(original_ms_index_, time_offset);
  }
  template <GainMode Mode, size_t NParms, bool ApplyBeam>
  void LoadAndApplyCorrectionsDispatch1(size_t n_antennas, std::complex<float>* visibility_row,
                                        const aocommon::MultiBandData& bands,
                                        const float* weight_buffer,
                                        const MSProvider::MetaData& metadata, size_t& time_offset,
                                        const float* average_correction_weights, const double* uvw,
                                        double interval) {
    const bool apply_forward = GetPsfMode() == PsfMode::kDirectionDependent;
    if (apply_forward) {
      LoadAndApplyCorrectionsDispatch2<Mode, NParms, ApplyBeam, true>(
          n_antennas, visibility_row, bands, weight_buffer, metadata, time_offset,
          average_correction_weights, uvw, interval);
    } else {
      LoadAndApplyCorrectionsDispatch2<Mode, NParms, ApplyBeam, false>(
          n_antennas, visibility_row, bands, weight_buffer, metadata, time_offset,
          average_correction_weights, uvw, interval);
    }
  }
  template <GainMode Mode, size_t NParms, bool ApplyBeam, bool ApplyForward>
  void LoadAndApplyCorrectionsDispatch2(size_t n_antennas, std::complex<float>* visibility_row,
                                        const aocommon::MultiBandData& bands,
                                        const float* weight_buffer,
                                        const MSProvider::MetaData& metadata, size_t& time_offset,
                                        const float* average_correction_weights, const double* uvw,
                                        double interval) {
    const bool has_h5_parm = visibility_modifier_.HasH5Parm();
    if (has_h5_parm) {
      LoadAndApplyCorrectionsImplementation<Mode, NParms, ApplyBeam, ApplyForward, true>(
          n_antennas, visibility_row, bands, weight_buffer, metadata, time_offset,
          average_correction_weights, uvw, interval);
    } else {
      LoadAndApplyCorrectionsImplementation<Mode, NParms, ApplyBeam, ApplyForward, false>(
          n_antennas, visibility_row, bands, weight_buffer, metadata, time_offset,
          average_correction_weights, uvw, interval);
    }
  }
  template <GainMode Mode, size_t NParms, bool ApplyBeam, bool ApplyForward, bool HasH5Parm>
  void LoadAndApplyCorrectionsImplementation(
      size_t n_antennas, std::complex<float>* visibility_row, const aocommon::MultiBandData& bands,
      const float* weight_buffer, const MSProvider::MetaData& metadata, size_t& time_offset,
      const float* average_correction_weights, const double* uvw, double interval) {
    LoadCorrections<ApplyBeam, HasH5Parm>(bands, metadata.time, metadata.field_id, time_offset);
    ApplyCorrections<Mode, NParms, ModifierBehaviour::kApplyAndSum, ApplyBeam, ApplyForward,
                     HasH5Parm>(n_antennas, visibility_row, bands[metadata.data_desc_id],
                                metadata.data_desc_id, weight_buffer, metadata.antenna1,
                                metadata.antenna2, time_offset, average_correction_weights, uvw,
                                interval);
  }
  template <bool ApplyBeam, bool HasH5Parm>
  void LoadCorrections(const aocommon::MultiBandData& bands, double time, size_t field_id,
                       size_t& time_offset) {
    if constexpr (ApplyBeam) {
#ifdef HAVE_EVERYBEAM
      visibility_modifier_.CacheBeamResponse(time, field_id, bands);
#else
      assert(false);
#endif
    }
    if constexpr (HasH5Parm) {
      visibility_modifier_.CacheParmResponse(time, bands, original_ms_index_, time_offset);
    }
  }
  /**
   * Applies the selected visibility modifier (selected by Mode)
   * solutions to the visibilities and computes the weight corresponding to the
   * combined effect.
   *
   * It is the responsibility of the caller to ensure that @ref
   * LoadCorrections() has been called prior to calling @ref ApplyCorrections()
   *
   * @tparam Behaviour See @ref ModifierBehaviour and @ref @ref
   * ApplyConjugatedParmResponse for more information
   */
  template <GainMode Mode, size_t NParms, ModifierBehaviour Behaviour, bool ApplyBeam,
            bool ApplyForward, bool HasH5Parm>
  void ApplyCorrections(size_t n_antennas, std::complex<float>* visibility_row,
                        const aocommon::BandData& band, size_t data_desc_id,
                        const float* weight_buffer, size_t antenna1, size_t antenna2,
                        size_t& time_offset, const float* correction_weights, const double* uvw,
                        double interval) {
    const BeamResponseMap& cached_beam_response = visibility_modifier_.GetCachedBeamResponse();

    ApplyCorrectionsWithMap<Mode, NParms, Behaviour, ApplyBeam, ApplyForward, HasH5Parm>(
        n_antennas, visibility_row, band, data_desc_id, weight_buffer, antenna1, antenna2,
        time_offset, correction_weights, uvw, interval, cached_beam_response);
  }

  template <GainMode Mode, size_t NParms, ModifierBehaviour Behaviour, bool ApplyBeam,
            bool ApplyForward, bool HasH5Parm>
  void ApplyCorrectionsWithMap(size_t n_antennas, std::complex<float>* visibility_row,
                               const aocommon::BandData& band, size_t data_desc_id,
                               const float* weight_buffer, size_t antenna1, size_t antenna2,
                               size_t& time_offset, const float* correction_weights,
                               const double* uvw, double interval,
                               const BeamResponseMap& beam_response) {
    if (settings_.apply_time_frequency_smearing) {
      ApplyCorrectionsWithMapImplementation<Mode, NParms, Behaviour, ApplyBeam, ApplyForward,
                                            HasH5Parm, true>(
          n_antennas, visibility_row, band, data_desc_id, weight_buffer, antenna1, antenna2,
          time_offset, correction_weights, uvw, interval, beam_response);
    } else {
      ApplyCorrectionsWithMapImplementation<Mode, NParms, Behaviour, ApplyBeam, ApplyForward,
                                            HasH5Parm, false>(
          n_antennas, visibility_row, band, data_desc_id, weight_buffer, antenna1, antenna2,
          time_offset, correction_weights, uvw, interval, beam_response);
    }
  }

  template <GainMode Mode, size_t NParms, ModifierBehaviour Behaviour, bool ApplyBeam,
            bool ApplyForward, bool HasH5Parm, bool ApplySmearing>
  void ApplyCorrectionsWithMapImplementation(size_t n_antennas, std::complex<float>* visibility_row,
                                             const aocommon::BandData& band, size_t data_desc_id,
                                             const float* weight_buffer, size_t antenna1,
                                             size_t antenna2, size_t& time_offset,
                                             const float* correction_weights, const double* uvw,
                                             double interval,
                                             const BeamResponseMap& beam_response) {
    std::array<const std::complex<float>*, 2> parm_responses;
    if constexpr (HasH5Parm) {
      parm_responses = visibility_modifier_.GetParmResponseForRow(
          original_ms_index_, data_desc_id, n_antennas, antenna1, antenna2, time_offset);
    }
    std::array<const aocommon::MC2x2F*, 2> beam_responses;
    if constexpr (ApplyBeam) {
#ifdef HAVE_EVERYBEAM
      beam_responses = visibility_modifier_.GetBeamResponseForRow(data_desc_id, antenna1, antenna2,
                                                                  beam_response);
#endif
    }
    const size_t n_channels = band.ChannelCount();
    const size_t n_visibilities = GetNVisibilities(Mode);
    SmearingTerms smearing_terms;
    if constexpr (ApplySmearing) {
      smearing_terms = visibility_modifier_.GetTimeFrequencySmearingTerms(uvw, interval);
    }

    for (size_t channel_index = 0; channel_index < n_channels; ++channel_index) {
      const aocommon::MC2x2F* beam1;
      const aocommon::MC2x2F* beam2;
      if constexpr (ApplyBeam) {
        beam1 = &beam_responses[0][channel_index];
        beam2 = &beam_responses[1][channel_index];
      }
      const std::complex<float>* parm1;
      const std::complex<float>* parm2;
      if constexpr (HasH5Parm) {
        parm1 = &parm_responses[0][channel_index * NParms];
        parm2 = &parm_responses[1][channel_index * NParms];
      }

      double smearing_factor = 1.0;
      if constexpr (ApplySmearing) {
        smearing_factor = smearing_terms.Factor(band, channel_index);
      }
      visibility_modifier_.ApplySingleCorrection<Mode, NParms, Behaviour, ApplyBeam, ApplyForward,
                                                 HasH5Parm, ApplySmearing>(
          visibility_row, weight_buffer, correction_weights, channel_index, parm1, parm2, *beam1,
          *beam2, smearing_factor);

      if constexpr (internal::ShouldApplyCorrection(Behaviour)) {
        visibility_row += n_visibilities;
      }
      if constexpr (internal::ShouldSumCorrection(Behaviour)) {
        weight_buffer += n_visibilities;
      }
    }
  }

  /**
   * Applies the selected visibility modifier (selected by Mode)
   * solution to a single visibility channel and/or computes the
   * weight corresponding to the combined effect.
   *
   * It is the responsibility of the caller to ensure that @ref
   * LoadCorrections() has been called prior to calling @ref ApplyCorrections()
   *
   * @tparam Behaviour See @ref ModifierBehaviour and @ref @ref
   * ApplyConjugatedParmResponse for more information
   */
  template <GainMode Mode, size_t NParms, ModifierBehaviour Behaviour, bool ApplyBeam,
            bool ApplyForward, bool HasH5Parm>
  inline void FindAndApplySingleCorrection(
      const std::complex<float>* parm_response, size_t channel_index, size_t n_channels,
      size_t data_desc_id, size_t n_antennas, std::complex<float>* visibility_row,
      const float* weight_buffer, size_t antenna1, size_t antenna2, const size_t& time_offset,
      const float* image_weights, const BeamResponseMap& cached_beam_response) {
    std::array<aocommon::MC2x2F, 2> beams;
    if constexpr (ApplyBeam) {
#ifdef HAVE_EVERYBEAM
      beams = visibility_modifier_.GetBeamResponseForVisibility(cached_beam_response, data_desc_id,
                                                                antenna1, antenna2, channel_index);
#endif
    }
    std::array<const std::complex<float>*, 2> parms;
    if constexpr (HasH5Parm) {
      parms = visibility_modifier_.GetParmResponseForVisibility<NParms>(
          parm_response, data_desc_id, n_antennas, antenna1, antenna2, channel_index, time_offset);
    }
    visibility_modifier_
        .ApplySingleCorrection<Mode, NParms, Behaviour, ApplyBeam, ApplyForward, HasH5Parm>(
            visibility_row, weight_buffer, image_weights, channel_index, parms[0], parms[1],
            beams[0], beams[1]);
  }

  /**
   * Initializes MS related data members, i.e. the @c _telescope and the
   * @c time_cache_ (i.e. point response) data in case a beam is applied on the facets and
   * EveryBeam is available and the @c _predictReader data member in case
   * @c isPredict is true.
   */
  void StartMeasurementSet(size_t ms_count, const MsProviderCollection::MsData& ms_data,
                           bool is_predict);

  /**
   * Write (modelled) visibilities to MS, provides an interface to
   * MSProvider::WriteModel(). Any active facet beam or solution corrections
   * are applied. Method is templated on the number of
   * polarizations (1, 2 or 4). The gain_mode can be used to
   * select an entry or entries from the gain matrix that should be used for the
   * correction.
   * @param buffer should on entry contain n_channels visibilities to be
   * written.
   */
  void WriteCollapsedVisibilities(MSProvider& ms_provider, size_t n_antennas, size_t data_desc_id,
                                  std::complex<float>* buffer, const double* uvw, double interval,
                                  size_t field_id, size_t antenna1, size_t antenna2, double time) {
    switch (n_vis_polarizations_) {
      case 1:
        WriteInstrumentalVisibilities(ms_provider, n_antennas, data_desc_id, buffer, uvw, interval,
                                      field_id, antenna1, antenna2, time);
        break;
      case 2:
        internal::ExpandData<2>(ms_provider.SelectedBands()[data_desc_id].ChannelCount(), buffer,
                                scratch_model_data_.data(), Polarization());
        WriteInstrumentalVisibilities(ms_provider, n_antennas, data_desc_id,
                                      scratch_model_data_.data(), uvw, interval, field_id, antenna1,
                                      antenna2, time);
        break;
      case 4:
        internal::ExpandData<4>(ms_provider.SelectedBands()[data_desc_id].ChannelCount(), buffer,
                                scratch_model_data_.data(), Polarization());
        WriteInstrumentalVisibilities(ms_provider, n_antennas, data_desc_id,
                                      scratch_model_data_.data(), uvw, interval, field_id, antenna1,
                                      antenna2, time);
        break;
    }
  }

  /**
   * Similar to @ref WriteCollapsedVisibilities(), but assumes the input are
   * instrumental visibilities.
   * To correct the visibilities that will be written without writing them call
   * @ref CorrectInstrumentalVisibilities() which @ref
   * WriteInstrumentalVisibilities() calls internally.
   * @param buffer n_polarizations x n_channels entries, which are the
   * instrumental visibilities.
   */
  void WriteInstrumentalVisibilities(MSProvider& ms_provider, size_t n_antennas,
                                     size_t data_desc_id, std::complex<float>* buffer,
                                     const double* uvw, double interval, size_t field_id,
                                     size_t antenna1, size_t antenna2, double time);
  /**
   * Perform the corrections required by to @ref WriteCollapsedVisibilities() in
   * memory.
   */
  void CorrectInstrumentalVisibilities(size_t n_antennas, const aocommon::MultiBandData& bands,
                                       size_t data_desc_id, std::complex<float>* buffer,
                                       const double* uvw, double interval, size_t field_id,
                                       size_t antenna1, size_t antenna2, double time);

  bool HasDenormalPhaseCentre() const { return l_shift_ != 0.0 || m_shift_ != 0.0; }

  double ImageWeight() const { return total_weight_ / GetNVisibilities(gain_mode_); }

  void ReadPredictMetaData(MSProvider::MetaData& metadata);

  void ResetVisibilityModifierCache(size_t ms_count);

  double PixelSizeX() const { return settings_.pixel_scale_x; }
  double PixelSizeY() const { return settings_.pixel_scale_y; }

  /**
   * This is the sum of the weights as given by the measurement set, before the
   * image weighting is applied.
   */
  double VisibilityWeightSum() const { return visibility_weight_sum_; }
  /**
   * The number of visibilities that were gridded.
   */
  size_t GriddedVisibilityCount() const { return gridded_visibility_count_; }
  /**
   * The maximum weight, after having applied the imaging weighting.
   */
  double MaxGriddedWeight() const { return max_gridded_weight_; }
  /**
   * The effective number of visibilities, taking into account imaging weighting
   * and visibility weighting. This number is relative to the "best" visibility:
   * if one visibility with a weight of 10 and 5 visibilities with
   * a weight of 4 were gridded, the effective number of visibilities is
   * (10 + 5 x 4) / 10 = 3
   */
  double EffectiveGriddedVisibilityCount() const { return ImageWeight() / MaxGriddedWeight(); }

  void ResetVisibilityCounters() {
    gridded_visibility_count_ = 0;
    total_weight_ = 0.0;
    max_gridded_weight_ = 0.0;
    visibility_weight_sum_ = 0.0;
  }

  void AddVisibilityCounts(size_t gridded_visibility_count, double total_weight,
                           double max_gridded_weight, double visibility_weight_sum) {
    std::lock_guard<std::mutex> lock(visibility_counter_mutex_);
    gridded_visibility_count_ += gridded_visibility_count;
    total_weight_ += total_weight;
    max_gridded_weight_ = std::max(max_gridded_weight_, max_gridded_weight);
    visibility_weight_sum_ += visibility_weight_sum;
  }

  bool DoSubtractModel() const { return do_subtract_model_; }
  void SetDoSubtractModel(bool do_subtract_model) { do_subtract_model_ = do_subtract_model; }
  PsfMode GetPsfMode() const { return psf_mode_; }
  void SetPsfMode(PsfMode psf_mode) { psf_mode_ = psf_mode; }
  VisibilityWeightingMode GetVisibilityWeightingMode() const { return visibility_weighting_mode_; }
  double MainImageDL() const { return main_image_dl_; }
  void SetMainImageDL(const double main_image_dl) { main_image_dl_ = main_image_dl; }
  double MainImageDM() const { return main_image_dm_; }
  void SetMainImageDM(const double main_image_dm) { main_image_dm_ = main_image_dm; }
  aocommon::Polarization Polarization() const { return polarization_; }
  void SetPolarization(aocommon::Polarization polarization) { polarization_ = polarization; }

  VisibilityModifier& GetVisibilityModifier() { return visibility_modifier_; };
  const VisibilityModifier& GetVisibilityModifier() const { return visibility_modifier_; };

  /**
   * @brief In case of facet-based imaging, the model data in the @param
   * MSProvider is reset to zeros in every major cycle, and predicted data
   * should be add-assigned to the model data (add_assign_model_ = true) rather
   * than overwriting it. For standard imaging (add_assign_model_ = false), the
   * model data should be overwritten.
   *
   * Shared writes avoid the need for this as the add-assign is done in memory
   * prior to writing. However add assign when writing is still necessary when
   * doing multiple polarizations. This holds for all polarizations if gridding
   * is done in parallel, otherwise it holds for all but the first polarization.
   */
  void SetAddAssignModel(bool is_facet, bool is_first_polarization) {
    // NB! It might seem like an oversight that add-assign is not also done for
    // multiple polarizations without facets; however this is okay because in
    // this case we write a separate model file per polarization instead of a
    // single model file. The exception would be IDG; however IDG uses
    // request_polarizations_at_once which bypasses this entirely.
    add_assign_model_ = is_facet;
    if (settings_.shared_facet_writes) {
      add_assign_model_ = settings_.parallelize_polarizations || !is_first_polarization;
    }
  }
  bool ShouldAddAssignModel() const { return add_assign_model_; }
  void SetIsFacet(bool is_facet) { is_facet_ = is_facet; }
  bool IsFacet() const { return is_facet_; }
  void SetLShift(const double l_shift) { l_shift_ = l_shift; }
  double LShift() const { return l_shift_; }
  void SetMShift(const double m_shift) { m_shift_ = m_shift; }
  double MShift() const { return m_shift_; }

  const ImageWeights* GetImageWeights() const { return precalculated_weight_info_; }
  void SetImageWeights(const ImageWeights* weights) { precalculated_weight_info_ = weights; }

  bool StoreImagingWeights() const { return store_imaging_weights_; }
  void SetStoreImagingWeights(bool store_imaging_weights) {
    store_imaging_weights_ = store_imaging_weights;
  }

  void SetWriterLockManager(JobScheduler* writer_lock_manager) {
    writer_lock_manager_ = writer_lock_manager;
  }
  void SetFacetGroupIndex(size_t index) { facet_group_index_ = index; }

  const Settings& GetSettings() const { return settings_; }

  GainMode GetGainMode() const { return gain_mode_; }

  /**
   * The average squared Mueller correction of all applied corrections,
   * excluding time-frequency smearing.
   * This is the weighted sum of squared Mueller matrices, divided by the sum of
   * weights. It is zero if no corrections are applied.
   * @sa VisibilityModifier::TotalCorrectionSum().
   */
  AverageCorrection GetAverageCorrection() const {
    if (ImageWeight() != 0.0) {
      return visibility_modifier_.TotalCorrectionSum() / ImageWeight();
    } else {
      return AverageCorrection();
    }
  }
  /**
   * The average squared Mueller correction. This is the weighted sum of
   * squared Mueller matrices, divided by the sum of weights.
   * It is zero if not both beam and solution corrections are applied.
   * @sa VisibilityModifier::TotalCorrectionSum().
   */
  AverageCorrection GetAverageBeamCorrection() const {
    if (ImageWeight() != 0.0) {
      return visibility_modifier_.BeamCorrectionSum() / ImageWeight();
    } else {
      return AverageCorrection();
    }
  }

  /**
   * Average gain correction weighted linearly by the time-frequency smearing response.
   * To correct facets from flat noise to flat gain, a facet needs to be divided by
   * GetAverageCorrectionWithSmearing() / sqrt(GetAverageCorrection()).
   * @sa VisibilityModifier::TotalCorrectionWithSmearingSum().
   */
  AverageCorrection GetAverageCorrectionWithSmearing() const {
    if (!settings_.apply_time_frequency_smearing) return GetAverageCorrection();
    if (ImageWeight() != 0.0) {
      return visibility_modifier_.TotalCorrectionWithSmearingSum() / ImageWeight();
    } else {
      return AverageCorrection();
    }
  }

  struct InversionRow {
    double uvw[3];
    double interval;
    std::complex<float>* data;
  };

  /* Compute shift factor for rotation toward phase center. */
  static double ComputePhaseCenterShift(double l_shift, double m_shift, const double* uvws) {
    const double dn = std::sqrt(1.0 - l_shift * l_shift - m_shift * m_shift) - 1.0;
    const double shift_factor = 2.0 * M_PI * (uvws[0] * l_shift + uvws[1] * m_shift + uvws[2] * dn);
    return shift_factor;
  }

  /* Rotate visibilities toward phase center if necessary. */
  template <size_t PolarizationCount>
  static void RotateVisibilitiesToPhaseCenter(double l_shift, double m_shift,
                                              const aocommon::BandData& band, const double* uvws,
                                              std::complex<float>* visibilities) {
    if (l_shift != 0.0 || m_shift != 0.0) {
      const double shift_factor = ComputePhaseCenterShift(l_shift, m_shift, uvws);
      RotateVisibilities<PolarizationCount>(band, shift_factor, visibilities);
    }
  }

  /* Rotate visibilities by pre-determined shift factor. */
  template <size_t PolarizationCount>
  static void RotateVisibilities(const aocommon::BandData& band, double shift_factor,
                                 std::complex<float>* visibilities) {
    for (size_t channel = 0; channel != band.ChannelCount(); ++channel) {
      RotateSingleVisibility<PolarizationCount>(band, shift_factor, channel, visibilities);
      visibilities += PolarizationCount;
    }
  }

  /* Rotate all polarizations of a single channel visibility toward phase center
   * if necessary. To rotate all channels see @RotateVisibilitiesToPhaseCenter
   */
  template <size_t PolarizationCount>
  static void RotateSingleVisibilityToPhaseCenter(double l_shift, double m_shift, size_t channel,
                                                  const aocommon::BandData& band,
                                                  const double* uvws,
                                                  std::complex<float>* visibilities) {
    if (l_shift != 0.0 || m_shift != 0.0) {
      const double shift_factor = ComputePhaseCenterShift(l_shift, m_shift, uvws);
      RotateSingleVisibility<PolarizationCount>(band, shift_factor, channel, visibilities);
    }
  }

  /* Rotate all polarizations of a single channel visibily by pre-determined
   * shift factor. */
  template <size_t PolarizationCount>
  static void RotateSingleVisibility(const aocommon::BandData& band, double shift_factor,
                                     size_t channel, std::complex<float>* visibilities) {
    const double w_shift_radians = shift_factor / band.ChannelWavelength(channel);
    const std::complex<float> phasor(std::cos(w_shift_radians), std::sin(w_shift_radians));
    for (size_t p = 0; p != PolarizationCount; ++p) {
      visibilities[p] *= phasor;
    }
  }

  size_t NumValuesPerSolution() const {
    if (visibility_modifier_.HasH5Parm()) {
      return visibility_modifier_.NValuesPerSolution(original_ms_index_);
    } else {
      return 0;
    }
  }

  /**
   * Read a row of visibility and weights from the msprovider
   *
   * Use this function to correctly populate an InversionRow structure and an
   * accompanying weight_buffer and model_buffer before calling @ref
   * CollapseVisibilities() or @ref ApplyWeightsAndCorrections()
   *
   * @param ms_reader The measurement set provider from which data will be read
   * @param row_data The caller must set this object up to point at the desired
   * portion of an allocated buffer into which the visibilities will be read.
   * After returning from this call the uvw paramater of this object will be
   * populated with the (u/v/w)InM values of `metadata`
   * @param weight_buffer An allocated buffer of size n_chan x n_pol to store
   * intermediate weights in. After returning from the call, these values will
   * hold the weights from `ms_reader`
   * @param model_buffer An allocated buffer of size n_chan x n_pol to store
   * intermediate model data in.
   */
  inline void ReadVisibilities(MSReader& ms_reader, std::complex<float>* row_data,
                               float* weight_buffer, std::complex<float>* model_buffer) {
    if (GetPsfMode() == PsfMode::kNone) {
      ms_reader.ReadData(row_data);
    }
    if (DoSubtractModel()) {
      ms_reader.ReadModel(model_buffer);
    }
    ms_reader.ReadWeights(weight_buffer);
  }

 protected:
  /**
   * Read a row of visibilities from the msprovider, and apply weights, flags
   * and a-terms.
   *
   * This function applies both the selected method of visibility weighting
   * (i.e. the weights that are normally stored in the WEIGHT_SPECTRUM column)
   * and the imaging weight (coming from uniform or Briggs weighting, etc).
   *
   * To read the data, this function requires scratch weight and model buffers
   * for storing intermediate values. Even if the caller does not need these
   * values, they still need to provide an already allocated buffer. This is to
   * avoid having to allocate memory within this method.
   *
   * This function collapses the visibilities in the polarization direction.
   * Gridders that grid a single polarization should use this method instead of
   * @ref GetInstrumentalVisibilities(). The output is stored in the first
   * n_channel elements of the visibility data buffer in @c row_data.
   *
   * @param ms_reader The measurement set provider from which data will be read
   * @param n_antennas The number of antennas
   * @param row_data The resulting weighted data
   * @param band The spectral band currently being imaged
   * @param weight_buffer An allocated buffer of size n_chan x n_pol to store
   * intermediate weights in. After returning from the call, these values will
   * hold the full applied weight (i.e. visibility weight * imaging weight).
   * @param model_buffer An allocated buffer of size n_chan x n_pol to store
   * intermediate model data in.
   * @param is_selected Per visibility whether that visibility will be gridded
   * in this pass. When the visibility is not gridded, its weight will not be
   * added to the relevant sums (visibility count, weight sum, etc.). This
   * buffer is of size n_chan; i.e. it is not specified per polarization.
   * @param metadata Metadata that has previously been read from a measurement
   * set provider
   */
  template <size_t NParms>
  inline void GetCollapsedVisibilities(MSReader& ms_reader, size_t n_antennas,
                                       InversionRow& row_data, float* weight_buffer,
                                       std::complex<float>* model_buffer, const bool* is_selected,
                                       const MSProvider::MetaData& metadata) {
    ReadVisibilities(ms_reader, row_data.data, weight_buffer, model_buffer);

    CollapseVisibilities<NParms>(n_antennas, row_data, ms_reader.Provider().SelectedBands(),
                                 weight_buffer, model_buffer, is_selected, metadata);

    if (StoreImagingWeights()) ms_reader.WriteImagingWeights(scratch_image_weights_.data());
  }

  /**
   * Same as @ref GetCollapsedVisibilities(), but without collapsing the
   * polarization direction. This implies that the output visibility buffer in
   * the row_data structure will contain n_channel x n_polarization elements.
   *
   * This function is only used by IDG. IDG shifts direction-dependent PSFs to
   * the centre of their cell itself, so the visibilities are modified without
   * that rotation. IDG does not smear PSFs, so the smearing is still done here.
   */
  template <size_t PolarizationCount, size_t NParms>
  inline void GetInstrumentalVisibilities(MSReader& ms_reader, size_t n_antennas,
                                          InversionRow& row_data, float* weight_buffer,
                                          std::complex<float>* model_buffer,
                                          const bool* is_selected,
                                          const MSProvider::MetaData& metadata) {
    const aocommon::MultiBandData& bands = ms_reader.Provider().SelectedBands();
    const aocommon::BandData& band = bands[metadata.data_desc_id];
    ReadVisibilities(ms_reader, row_data.data, weight_buffer, model_buffer);

    // Delay the rotation, but not the smearing, as explained above.
    ModifyVisibilities<PolarizationCount, true, false>(row_data.data, row_data.uvw,
                                                       row_data.interval, band, model_buffer);

    CalculateWeightsImplementation<PolarizationCount>(weight_buffer, scratch_image_weights_.data(),
                                                      row_data.uvw, band, is_selected);

    ApplyWeightsAndCorrections<NParms>(n_antennas, row_data, bands, weight_buffer, metadata);

    if (StoreImagingWeights()) ms_reader.WriteImagingWeights(scratch_image_weights_.data());
  }

  /**
   * @brief Apply corrections as well as visibility and imaging weights
   * Also computes the weight corresponding to the
   * combined effect of the corrections.
   *
   * Requires `scratch_image_weights_` to be populated which is usually done by
   * calling @ref CalculateWeights()
   */
  template <size_t NParms>
  void ApplyWeightsAndCorrections(size_t n_antennas, InversionRow& row_data,
                                  const aocommon::MultiBandData& bands, float* weight_buffer,
                                  const MSProvider::MetaData& metadata);

  /**
   * Apply weights, flags and a-terms to a row of visibility data that has been
   * read by @ref ReadVisibilities() and collapse in the polarization direction
   *
   * This function applies both the selected method of visibility weighting
   * (i.e. the weights that are normally stored in the WEIGHT_SPECTRUM column)
   * and the imaging weight (coming from uniform or Briggs weighting, etc).
   *
   * To read the data, this function requires scratch weight and model buffers
   * for storing intermediate values. Even if the caller does not need these
   * values, they still need to provide an already allocated buffer. This is to
   * avoid having to allocate memory within this method.
   *
   * This function collapses the visibilities in the polarization direction.
   * Gridders that grid a single polarization should use this method instead of
   * @ref ApplyWeightsAndCorrections(). The output is stored in the first
   * n_channel elements of the visibility data buffer in @c row_data.
   *
   * Normally set to one when imaging a single
   * polarization. It may be set to 2 or 4 for IDG as it images multiple
   * polarizations at once, and it may be set to 2 or 4 when applying
   * solutions.
   * @param row_data The resulting weighted data
   * @param band The spectral band currently being imaged
   * @param weight_buffer An allocated buffer of size n_chan x n_pol to store
   * intermediate weights in. After returning from the call, these values will
   * hold the full applied weight (i.e. visibility weight * imaging weight).
   * @param model_buffer An allocated buffer of size n_chan x n_pol to store
   * intermediate model data in.
   * @param is_selected Per visibility whether that visibility will be gridded
   * in this pass. When the visibility is not gridded, its weight will not be
   * added to the relevant sums (visibility count, weight sum, etc.). This
   * buffer is of size n_chan; i.e. it is not specified per polarization.
   * @param metadata Metadata that has previously been read from a measurement
   * set provider
   */
  template <size_t NParms>
  inline void CollapseVisibilities(size_t n_antennas, InversionRow& row_data,
                                   const aocommon::MultiBandData& bands, float* weight_buffer,
                                   std::complex<float>* model_buffer, const bool* is_selected,
                                   const MSProvider::MetaData& metadata) {
    switch (n_vis_polarizations_) {
      case 1:
        ModifyVisibilities<1, false, false>(row_data.data, row_data.uvw, row_data.interval,
                                            bands[metadata.data_desc_id], model_buffer);
        CalculateWeightsImplementation<1>(weight_buffer, scratch_image_weights_.data(),
                                          row_data.uvw, bands[metadata.data_desc_id], is_selected);
        ApplyWeightsAndCorrections<NParms>(n_antennas, row_data, bands, weight_buffer, metadata);
        break;
      case 2:
        ModifyVisibilities<2, false, false>(row_data.data, row_data.uvw, row_data.interval,
                                            bands[metadata.data_desc_id], model_buffer);
        CalculateWeightsImplementation<2>(weight_buffer, scratch_image_weights_.data(),
                                          row_data.uvw, bands[metadata.data_desc_id], is_selected);
        ApplyWeightsAndCorrections<NParms>(n_antennas, row_data, bands, weight_buffer, metadata);
        internal::CollapseData<2>(bands[metadata.data_desc_id].ChannelCount(), row_data.data,
                                  Polarization());
        break;
      case 4:
        ModifyVisibilities<4, false, false>(row_data.data, row_data.uvw, row_data.interval,
                                            bands[metadata.data_desc_id], model_buffer);
        CalculateWeightsImplementation<4>(weight_buffer, scratch_image_weights_.data(),
                                          row_data.uvw, bands[metadata.data_desc_id], is_selected);
        ApplyWeightsAndCorrections<NParms>(n_antennas, row_data, bands, weight_buffer, metadata);
        internal::CollapseData<4>(bands[metadata.data_desc_id].ChannelCount(), row_data.data,
                                  Polarization());
        break;
    }
  }

 private:
  /**
   * @brief Apply visibility and imaging weights
   * Requires `scratch_image_weights_` to be populated which is usually done by
   * calling @ref CalculateWeights(). The @p weight_buffer will be updated to
   * hold both the visibility weight and the imaging weight.
   */
  template <GainMode Mode>
  void ApplyWeights(std::complex<float>* visibility_row, const size_t channel_count,
                    float* weight_buffer, const float* image_weights,
                    size_t& gridded_visibility_count, double& total_weight,
                    double& max_gridded_weight, double& visibility_weight_sum);

  template <GainMode Mode>
  void ApplyWeights(std::complex<float>* visibility_row, const size_t channel_count,
                    float* weight_buffer) {
    ApplyWeights<Mode>(visibility_row, channel_count, weight_buffer, scratch_image_weights_.data(),
                       gridded_visibility_count_, total_weight_, max_gridded_weight_,
                       visibility_weight_sum_);
  }

  /**
   * @brief Applies both the conjugated h5 parm
   * solutions to the visibilities and computes the weight corresponding to the
   * combined effect.
   *
   * @param apply_forward If true, also apply the forward (non-conjugated) gain.
   *                      Used for generating a direction dependent psf, where
   *                      both the (forward) gain needs to be applied for the
   *                      predict/degridding step
   *                      and the conjugate gain for the gridding step
   */
  template <size_t PolarizationCount, GainMode GainEntry>
  void ApplyConjugatedH5Parm(MSReader& ms_reader, const std::vector<std::string>& antenna_names,
                             InversionRow& row_data, const aocommon::BandData& band,
                             const float* weight_buffer, bool apply_forward = false);

  template <bool SharedReads>
  void ModifyVisibilities(std::complex<float>* visibilities, const double* uvws, double interval,
                          const aocommon::BandData& band, const std::complex<float>* model) const {
    switch (n_vis_polarizations_) {
      case 1:
        ModifyVisibilities<1, SharedReads, SharedReads>(visibilities, uvws, interval, band, model);
        break;
      case 2:
        ModifyVisibilities<2, SharedReads, SharedReads>(visibilities, uvws, interval, band, model);
        break;
      case 4:
        ModifyVisibilities<4, SharedReads, SharedReads>(visibilities, uvws, interval, band, model);
        break;
    }
  }

  /**
   * When doing PSF imaging fill the visibilities with 1 and then phase
   * rotate if necessary.
   *
   * Subtracts model from visibilities if appropriate.
   *
   * When `DelayDdRotation` is true, the rotation of direction-dependent PSFs is
   * not done here and must be applied later during the gridding process. When
   * `DelaySmearing` is true, the same holds for the smearing of all PSFs. A
   * buffer for shared reads is gridded by all facets, which each need their
   * own rotation and smearing, so it delays both to the correction callback;
   * See @ref VisibilityCallbackBuffer for this.
   */
  template <size_t PolarizationCount, bool DelayDdRotation, bool DelaySmearing>
  void ModifyVisibilities(std::complex<float>* visibilities, const double* uvws, double interval,
                          const aocommon::BandData& band, const std::complex<float>* model) const {
    const PsfMode psf_mode = GetPsfMode();
    const std::size_t data_size = band.ChannelCount() * PolarizationCount;
    if (psf_mode != PsfMode::kNone) {
      if constexpr (PolarizationCount == 4) {
        // Construct a unit visibility of the right polarization.
        std::complex<float> polarized_unit_visibility[4];
        aocommon::polarization::ConvertToLinear<float>(1.0f, polarization_,
                                                       polarized_unit_visibility);
        for (size_t i = 0; i != data_size; i += PolarizationCount) {
          std::copy_n(polarized_unit_visibility, PolarizationCount, &visibilities[i]);
        }
      } else {
        // Visibilities for a Stokes I point source at the phase centre are all
        // ones
        std::fill_n(visibilities, data_size, 1.0f);
      }
      double l_shift = 0.0;
      double m_shift = 0.0;
      if (psf_mode == PsfMode::kSingle) {
        // The point source is shifted to the centre of the main image
        l_shift = MainImageDL();
        m_shift = MainImageDM();
      } else {  // psf_mode == PsfMode::kDirectionDependent
        // The point source is shifted to the centre of the current DdPsf
        // position
        l_shift = LShift();
        m_shift = MShift();
      }
      // When using a shared visibility buffer for shared reads we need to delay
      // the smearing to inside the same callback where we handle corrections,
      // because it depends on the direction of each facet.
      if (settings_.apply_time_frequency_smearing && !DelaySmearing) {
        // Corrections such as solutions and beam are performed later, but
        // smearing is normally not corrected for in the imaging direction
        // (only during prediction). However, when using DD PSFs, the PSFs
        // should reflect the smearing, so do this here.
        visibility_modifier_.ApplyTimeFrequencySmearing(visibilities, uvws, interval, band,
                                                        n_vis_polarizations_);
      }
      // When using a shared visibility buffer for shared reads we need to delay
      // direction dependent visibility rotation to inside the same callback
      // where we handle corrections.
      const bool delay_rotation = DelayDdRotation && psf_mode == PsfMode::kDirectionDependent;
      if (!delay_rotation) {
        RotateVisibilitiesToPhaseCenter<PolarizationCount>(l_shift, m_shift, band, uvws,
                                                           visibilities);
      }
    }

    if (DoSubtractModel()) {
      const std::complex<float>* model_iter = model;
      for (std::complex<float>* iter = visibilities; iter != visibilities + data_size; ++iter) {
        *iter -= *model_iter;
        model_iter++;
      }
    }
  }

  inline void CalculateWeights(float* weights, float* image_weights, const double* uvws,
                               const aocommon::BandData& band, const bool* is_selected) const;

  template <size_t PolarizationCount>
  void CalculateWeightsImplementation(float* weights, float* image_weights, const double* uvws,
                                      const aocommon::BandData& band,
                                      const bool* is_selected) const;

  void InitializePointResponse(const MsProviderCollection::MsData& ms_data);

  template <GainMode Mode>
  void WriteInstrumentalVisibilities(MSProvider& ms_provider, size_t n_antennas,
                                     size_t data_desc_id, std::complex<float>* buffer,
                                     const double* uvw, double interval, size_t field_id,
                                     size_t antenna1, size_t antenna2, double time);
  template <GainMode Mode>
  void CorrectInstrumentalVisibilities(size_t n_antennas, const aocommon::MultiBandData& bands,
                                       size_t data_desc_id, std::complex<float>* buffer,
                                       const double* uvw, double interval, size_t field_id,
                                       size_t antenna1, size_t antenna2, double time);

  const Settings& settings_;

  VisibilityWeightingMode visibility_weighting_mode_ =
      VisibilityWeightingMode::NormalVisibilityWeighting;

  // Reset by the gridders at the start of each inversion, incremented during
  // gridding
  size_t gridded_visibility_count_ = 0;
  double total_weight_ = 0.0;
  double max_gridded_weight_ = 0.0;
  double visibility_weight_sum_ = 0.0;
  std::mutex visibility_counter_mutex_;

  // These members are set from the job during InitializeGridderForJob
  bool do_subtract_model_ = false;
  bool add_assign_model_ = false;
  bool is_facet_ = false;
  bool store_imaging_weights_ = false;
  double main_image_dl_ = 0.0;
  double main_image_dm_ = 0.0;
  double l_shift_ = 0.0;
  double m_shift_ = 0.0;
  aocommon::Polarization polarization_ = aocommon::Polarization::StokesI;
  const ImageWeights* precalculated_weight_info_ = nullptr;
  PsfMode psf_mode_ = PsfMode::kNone;

  /// These members are initialised from MsData during StartMeasurementSet
  size_t n_vis_polarizations_ = 1;
  size_t original_ms_index_ = 0;
  VisibilityModifier visibility_modifier_;
  GainMode gain_mode_ = GainMode::kTrace;
  /// Used in WriteCollapsedVisibilities() to expand visibilities into.
  aocommon::UVector<std::complex<float>> scratch_model_data_;
  aocommon::UVector<float> scratch_image_weights_;

  /* @p _facetGroupIndex and @p _msIndex in conjunction with the @p GetMsCount()
   * determine the index in the _writerGroupLocks vector, having size
   * FacetGroupCount() * GetMsCount().
   * These variable are only relevant for prediction.
   */
  size_t facet_group_index_ = 0;
  JobScheduler* writer_lock_manager_ = nullptr;
  size_t writer_lock_index_ = 0;
  std::unique_ptr<MSReader> predict_reader_;

  /* @ref MsGridderManager needs to access various methods that we would
   * otherwise need to make public, as only certain parts of the code should
   * access these methods we make @ref MsGridderManager a friend instead.
   */
  friend class MSGridderManager;
};

template <GainMode Mode>
inline void MsGridderData::ApplyWeights(std::complex<float>* visibility_row,
                                        const size_t channel_count, float* weight_buffer,
                                        const float* image_weights,
                                        size_t& gridded_visibility_count, double& total_weight,
                                        double& max_gridded_weight, double& visibility_weight_sum) {
  const size_t n_pols = GetNVisibilities(Mode);

  for (size_t channel = 0; channel < channel_count; channel++) {
    for (size_t pol = 0; pol < n_pols; pol++) {
      size_t i = channel * n_pols + pol;

      const float cumWeight = weight_buffer[i] * image_weights[channel];
      // We can use the boolean for computation instead of an if-condition
      // within the loop. This allows the inner part of the loop to be
      // autovectorized more easily.
      const bool has_weight = cumWeight != 0.0;
      if (pol == 0) {
        // Visibility weight sum is the sum of weights excluding imaging weights
        visibility_weight_sum += weight_buffer[i] * has_weight;
        max_gridded_weight = std::max(static_cast<double>(cumWeight), max_gridded_weight);
        gridded_visibility_count += has_weight;
      }
      // Total weight includes imaging weights
      total_weight += cumWeight;
      weight_buffer[i] = cumWeight;
      visibility_row[i] *= cumWeight;
    }
  }
}

inline void MsGridderData::CalculateWeights(float* weights, float* image_weights,
                                            const double* uvws, const aocommon::BandData& band,
                                            const bool* is_selected) const {
  switch (n_vis_polarizations_) {
    case 1:
      CalculateWeightsImplementation<1>(weights, image_weights, uvws, band, is_selected);

      break;
    case 2:
      CalculateWeightsImplementation<2>(weights, image_weights, uvws, band, is_selected);
      break;
    case 4:
      CalculateWeightsImplementation<4>(weights, image_weights, uvws, band, is_selected);
      break;
  }
}

template <size_t PolarizationCount>
void MsGridderData::CalculateWeightsImplementation(float* weights, float* image_weights,
                                                   const double* uvws,
                                                   const aocommon::BandData& band,
                                                   const bool* is_selected) const {
  // Any visibilities that are not gridded in this pass
  // should not contribute to the weight sum, so set these
  // to have zero weight.
  for (size_t ch = 0; ch != band.ChannelCount(); ++ch) {
    for (size_t p = 0; p != PolarizationCount; ++p) {
      if (!is_selected[ch]) weights[ch * PolarizationCount + p] = 0.0;
    }
  }

  const std::size_t data_size = band.ChannelCount() * PolarizationCount;
  switch (GetVisibilityWeightingMode()) {
    case VisibilityWeightingMode::NormalVisibilityWeighting:
      // The weight buffer already contains the visibility weights: do nothing
      break;
    case VisibilityWeightingMode::SquaredVisibilityWeighting:
      // Square the visibility weights
      for (size_t i = 0; i != data_size; ++i) weights[i] *= weights[i];
      break;
    case VisibilityWeightingMode::UnitVisibilityWeighting:
      // Set the visibility weights to one
      for (size_t i = 0; i != data_size; ++i) {
        if (weights[i] != 0.0) weights[i] = 1.0f;
      }
      break;
  }

  // Precompute imaging weights
  for (size_t ch = 0; ch != band.ChannelCount(); ++ch) {
    const double u = uvws[0] / band.ChannelWavelength(ch);
    const double v = uvws[1] / band.ChannelWavelength(ch);
    image_weights[ch] = GetImageWeights()->GetWeight(u, v);
  }
}

// Apply corrections as well as visibility and imaging weights
template <size_t NParms>
void MsGridderData::ApplyWeightsAndCorrections(size_t n_antennas, InversionRow& row_data,
                                               const aocommon::MultiBandData& bands, float* weights,
                                               const MSProvider::MetaData& metadata) {
  switch (gain_mode_) {
    case GainMode::kXX:
      LoadAndApplyCorrections<GainMode::kXX, NParms>(n_antennas, row_data.data, bands, weights,
                                                     metadata, scratch_image_weights_.data(),
                                                     row_data.uvw, row_data.interval);
      ApplyWeights<GainMode::kXX>(row_data.data, bands[metadata.data_desc_id].ChannelCount(),
                                  weights);
      break;
    case GainMode::kYY:
      LoadAndApplyCorrections<GainMode::kYY, NParms>(n_antennas, row_data.data, bands, weights,
                                                     metadata, scratch_image_weights_.data(),
                                                     row_data.uvw, row_data.interval);
      ApplyWeights<GainMode::kYY>(row_data.data, bands[metadata.data_desc_id].ChannelCount(),
                                  weights);
      break;
    case GainMode::kTrace:
      LoadAndApplyCorrections<GainMode::kTrace, NParms>(n_antennas, row_data.data, bands, weights,
                                                        metadata, scratch_image_weights_.data(),
                                                        row_data.uvw, row_data.interval);
      ApplyWeights<GainMode::kTrace>(row_data.data, bands[metadata.data_desc_id].ChannelCount(),
                                     weights);
      break;
    case GainMode::k2VisDiagonal: {
      const size_t n_channels = bands[metadata.data_desc_id].ChannelCount();
      // WgridrsATermGridder does not separate Stokes I from Q. The PSF needs the same weights.
      if (settings_.use_wgridrs && settings_.GriddingUsesATerms()) {
        internal::Average2CorrWeights(weights, n_channels);
      }
      LoadAndApplyCorrections<GainMode::k2VisDiagonal, NParms>(
          n_antennas, row_data.data, bands, weights, metadata, scratch_image_weights_.data(),
          row_data.uvw, row_data.interval);
      ApplyWeights<GainMode::k2VisDiagonal>(row_data.data, n_channels, weights);
    } break;
    case GainMode::kFull: {
      const size_t n_channels = bands[metadata.data_desc_id].ChannelCount();
      internal::Average4CorrWeights(weights, n_channels);
      LoadAndApplyCorrections<GainMode::kFull, NParms>(n_antennas, row_data.data, bands, weights,
                                                       metadata, scratch_image_weights_.data(),
                                                       row_data.uvw, row_data.interval);
      ApplyWeights<GainMode::kFull>(row_data.data, n_channels, weights);
    } break;
    default:
      throw std::runtime_error("Invalid combination of visibility polarizations and gain mode");
  }
}

inline void MsGridderData::WriteInstrumentalVisibilities(MSProvider& ms_provider, size_t n_antennas,
                                                         size_t data_desc_id,
                                                         std::complex<float>* buffer,
                                                         const double* uvw, double interval,
                                                         size_t field_id, size_t antenna1,
                                                         size_t antenna2, double time) {
  switch (gain_mode_) {
    case GainMode::kXX:
      WriteInstrumentalVisibilities<GainMode::kXX>(ms_provider, n_antennas, data_desc_id, buffer,
                                                   uvw, interval, field_id, antenna1, antenna2,
                                                   time);
      break;
    case GainMode::kYY:
      WriteInstrumentalVisibilities<GainMode::kYY>(ms_provider, n_antennas, data_desc_id, buffer,
                                                   uvw, interval, field_id, antenna1, antenna2,
                                                   time);
      break;
    case GainMode::kTrace:
      WriteInstrumentalVisibilities<GainMode::kTrace>(ms_provider, n_antennas, data_desc_id, buffer,
                                                      uvw, interval, field_id, antenna1, antenna2,
                                                      time);
      break;
    case GainMode::k2VisDiagonal:
      WriteInstrumentalVisibilities<GainMode::k2VisDiagonal>(ms_provider, n_antennas, data_desc_id,
                                                             buffer, uvw, interval, field_id,
                                                             antenna1, antenna2, time);
      break;
    case GainMode::kFull:
      WriteInstrumentalVisibilities<GainMode::kFull>(ms_provider, n_antennas, data_desc_id, buffer,
                                                     uvw, interval, field_id, antenna1, antenna2,
                                                     time);
      break;
  }
}

inline void MsGridderData::CorrectInstrumentalVisibilities(
    size_t n_antennas, const aocommon::MultiBandData& bands, size_t data_desc_id,
    std::complex<float>* buffer, const double* uvw, double interval, size_t field_id,
    size_t antenna1, size_t antenna2, double time) {
  switch (gain_mode_) {
    case GainMode::kXX:
      CorrectInstrumentalVisibilities<GainMode::kXX>(n_antennas, bands, data_desc_id, buffer, uvw,
                                                     interval, field_id, antenna1, antenna2, time);
      break;
    case GainMode::kYY:
      CorrectInstrumentalVisibilities<GainMode::kYY>(n_antennas, bands, data_desc_id, buffer, uvw,
                                                     interval, field_id, antenna1, antenna2, time);
      break;
    case GainMode::kTrace:
      CorrectInstrumentalVisibilities<GainMode::kTrace>(n_antennas, bands, data_desc_id, buffer,
                                                        uvw, interval, field_id, antenna1, antenna2,
                                                        time);
      break;
    case GainMode::k2VisDiagonal:
      CorrectInstrumentalVisibilities<GainMode::k2VisDiagonal>(n_antennas, bands, data_desc_id,
                                                               buffer, uvw, interval, field_id,
                                                               antenna1, antenna2, time);
      break;
    case GainMode::kFull:
      CorrectInstrumentalVisibilities<GainMode::kFull>(n_antennas, bands, data_desc_id, buffer, uvw,
                                                       interval, field_id, antenna1, antenna2,
                                                       time);
      break;
  }
}

template <GainMode Mode>
void MsGridderData::WriteInstrumentalVisibilities(MSProvider& ms_provider, size_t n_antennas,
                                                  size_t data_desc_id, std::complex<float>* buffer,
                                                  const double* uvw, double interval,
                                                  size_t field_id, size_t antenna1, size_t antenna2,
                                                  double time) {
  CorrectInstrumentalVisibilities<Mode>(n_antennas, ms_provider.SelectedBands(), data_desc_id,
                                        buffer, uvw, interval, field_id, antenna1, antenna2, time);
  {
    std::unique_ptr<JobScheduler::WriterLock> lock =
        writer_lock_manager_->GetLock(writer_lock_index_);
    ms_provider.WriteModel(buffer, ShouldAddAssignModel());
  }
  ms_provider.NextOutputRow();
}

template <GainMode Mode>
void MsGridderData::CorrectInstrumentalVisibilities(size_t n_antennas,
                                                    const aocommon::MultiBandData& bands,
                                                    size_t data_desc_id,
                                                    std::complex<float>* buffer, const double* uvw,
                                                    double interval, size_t field_id,
                                                    size_t antenna1, size_t antenna2, double time) {
  assert(GetPsfMode() == PsfMode::kNone);  // The PSF is never predicted.

#ifdef HAVE_EVERYBEAM
  if (settings_.apply_facet_beam) {
    visibility_modifier_.CacheBeamResponse(time, field_id, bands);
    visibility_modifier_.ApplyBeamResponse<Mode>(buffer, bands[data_desc_id], data_desc_id,
                                                 antenna1, antenna2);
  }
#endif

  if (visibility_modifier_.HasH5Parm()) {
    assert(!settings_.facet_region_filename.empty());
    size_t time_offset = visibility_modifier_.GetTimeOffset(original_ms_index_);
    visibility_modifier_.CacheParmResponse(time, bands, original_ms_index_, time_offset);
    visibility_modifier_.ApplyParmResponseForRowWithTime<Mode>(
        buffer, original_ms_index_, bands[data_desc_id].ChannelCount(), data_desc_id, n_antennas,
        antenna1, antenna2, time_offset);
    visibility_modifier_.SetTimeOffset(original_ms_index_, time_offset);
  }
  if (settings_.apply_time_frequency_smearing) {
    visibility_modifier_.ApplyTimeFrequencySmearing(buffer, uvw, interval, bands[data_desc_id],
                                                    n_vis_polarizations_);
  }
}

}  // namespace wsclean

#endif  // WSCLEAN_GRIDDING_MS_GRIDDER_DATA_H_
