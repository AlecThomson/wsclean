#include "visibilitycallback.h"

#include <algorithm>
#include <cassert>
#include <vector>

#include "../gridding/msgridder.h"

namespace wsclean {
namespace {

/**
 * Corrects and collapses one visibility, see @ref SelectVisibilityCallback().
 *
 * With irregular data (`IsIrregular`), such as multi-band data or frequency
 * BDA, every row has its own data descriptor and thus its own band and number
 * of channels. Row `r` then holds the visibilities with an
 * index in [RowOffset(r), RowOffset(r + 1)), see @ref RowLookup.
 */
template <GainMode Mode, size_t NPolarizations, size_t NParms, bool ApplyBeam, bool ApplyForward,
          bool HasH5Parm, bool RotateDdPsf, bool SmearPsf, bool IsIrregular>
const std::complex<float> VisibilityCallback(size_t index, const VisibilityCallbackData &data) {
  MsGridder *gridder = data.gridder;
  const double *uvws = data.uvws;
  // Calculate offsets
  size_t row;
  size_t channel;
  if constexpr (IsIrregular) {
    // This is done for every visibility. A binary search over the row
    // offsets was measured to take a large part of the gridding time, which
    // is why a lookup is used.
    row = data.row_lookup->FindRow(index);
    channel = index - data.row_lookup->RowOffset(row);
  } else {
    row = index / data.n_channels;
    channel = index % data.n_channels;
  }
  const size_t data_desc_id = IsIrregular ? data.data_desc_ids[row] : data.data_desc_id;
  const aocommon::BandData &selected_band =
      IsIrregular ? (*data.bands)[data_desc_id] : data.selected_band;
  const size_t n_channels = IsIrregular ? selected_band.ChannelCount() : data.n_channels;
  std::complex<float> visibilities_temp[NPolarizations];
  std::copy_n(&data.visibilities[index * NPolarizations], NPolarizations, visibilities_temp);

  // Apply the rotation of a direction-dependent PSF and the smearing of a PSF.
  // These depend on the direction of the facet, so they can not be applied to
  // the shared buffer.
  if constexpr (RotateDdPsf) {
    double dl = gridder->LShift();
    double dm = gridder->MShift();
    gridder->RotateSingleVisibilityToPhaseCenter<NPolarizations>(
        dl, dm, channel, selected_band, uvws + (row * 3), &visibilities_temp[0]);
  }
  if constexpr (SmearPsf) {
    const float smearing_factor = gridder->GetVisibilityModifier().TimeFrequencySmearingFactor(
        uvws + (row * 3), data.intervals[row], selected_band, channel);
    for (std::complex<float> &visibility : visibilities_temp) visibility *= smearing_factor;
  }

  // Apply correction. A psf without corrections only uses this callback for its
  // rotation and smearing, and then has no antennas or time offsets.
  if constexpr (ApplyBeam || HasH5Parm) {
    // Retrieve value for offsets
    const std::pair<size_t, size_t> &antenna_pair = data.antennas[row];
    const size_t &time_offset = data.time_offsets[row];
    const aocommon::VectorMap<std::vector<aocommon::MC2x2F>> empty_beam_response;
    const aocommon::VectorMap<std::vector<aocommon::MC2x2F>> &cached_beam_response =
        ApplyBeam ? data.beam_response.GetCachedBeamResponseForRow(row) : empty_beam_response;
    const std::complex<float> *parm_response =
        IsIrregular ? data.band_parm_responses[data_desc_id] : data.parm_response;
    gridder->FindAndApplySingleCorrection<Mode, NParms, ModifierBehaviour::kApply, ApplyBeam,
                                          ApplyForward, HasH5Parm>(
        parm_response, channel, n_channels, data_desc_id, data.n_antennas, visibilities_temp,
        nullptr, antenna_pair.first, antenna_pair.second, time_offset, nullptr,
        cached_beam_response);
  }
  if constexpr (NPolarizations > 1) {
    internal::CollapseData<NPolarizations>(1, visibilities_temp, gridder->Polarization());
  }
  return visibilities_temp[0];
}

template <GainMode Mode, size_t NParms, bool... Flags>
VisibilityCallbackFunction *Select() {
  return &VisibilityCallback<Mode, GetNVisibilities(Mode), NParms, Flags...>;
}

// Turns the first flag into a template argument, until none are left.
template <GainMode Mode, size_t NParms, bool... Flags, typename... Remaining>
VisibilityCallbackFunction *Select(bool flag, Remaining... remaining) {
  return flag ? Select<Mode, NParms, Flags..., true>(remaining...)
              : Select<Mode, NParms, Flags..., false>(remaining...);
}

template <GainMode Mode>
VisibilityCallbackFunction *SelectForMode(const VisibilityCallbackData &data) {
  const MsGridder &gridder = *data.gridder;
  const bool rotate_dd_psf = gridder.GetPsfMode() == PsfMode::kDirectionDependent;
  const bool apply_forward = rotate_dd_psf;
  const bool smear_psf = data.intervals != nullptr;
  const bool is_irregular = !data.data_desc_ids.empty();
  const auto select = [&]<size_t NParms>() {
    return Select<Mode, NParms>(gridder.WillApplyBeam(), apply_forward,
                                gridder.WillApplySolutions(), rotate_dd_psf, smear_psf,
                                is_irregular);
  };
  return gridder.NumValuesPerSolution() == 2 ? select.template operator()<2>()
                                             : select.template operator()<4>();
}

}  // namespace

VisibilityCallbackFunction *SelectVisibilityCallback(GainMode mode,
                                                     [[maybe_unused]] size_t n_polarizations,
                                                     const VisibilityCallbackData &data) {
  assert(n_polarizations == GetNVisibilities(mode));
  switch (mode) {
    case GainMode::kXX:
      return SelectForMode<GainMode::kXX>(data);
    case GainMode::kYY:
      return SelectForMode<GainMode::kYY>(data);
    case GainMode::k2VisDiagonal:
      return SelectForMode<GainMode::k2VisDiagonal>(data);
    case GainMode::kTrace:
      return SelectForMode<GainMode::kTrace>(data);
    case GainMode::kFull:
      return SelectForMode<GainMode::kFull>(data);
  }
  assert(false);
  return nullptr;
}

}  // namespace wsclean
