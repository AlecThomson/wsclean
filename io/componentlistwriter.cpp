#include "componentlistwriter.h"

#include "../main/settings.h"

#include "../structures/primarybeam.h"
#include "../structures/imagingtable.h"

#include <aocommon/image.h>
#include <aocommon/logger.h>

#include <schaapcommon/facets/facet.h>

#include <radler/component_list.h>

using aocommon::Logger;

namespace wsclean {
namespace {

/**
 * Calculate the facets correction factors at the resolution of deconvolution.
 * In Radler, the high-res channels are averaged if the deconvolution channels
 * option is set. The weights of the images are used during averaging (see
 * ImageSet::LoadAndAverage() in Radler), and the correction factors are therefore
 * averaged with the same weighting.
 */
std::vector<std::vector<double>> AverageCorrectionFactors(
    const std::vector<std::vector<double>>& correction_factors,
    std::span<const double> weights_per_channel, size_t output_channels) {
  const size_t input_channels = correction_factors.size();
  assert(input_channels >= output_channels);
  assert(input_channels == weights_per_channel.size());
  std::vector<std::vector<double>> result(output_channels);
  std::vector<double> weight_sums(output_channels, 0.0);

  for (size_t input_index = 0; input_index != input_channels; ++input_index) {
    const size_t output_index = (input_index * output_channels) / input_channels;
    const size_t n_facets = correction_factors[input_index].size();
    result[output_index].resize(n_facets);
    weight_sums[output_index] += weights_per_channel[input_index];
    for (size_t facet_index = 0; facet_index != n_facets; ++facet_index) {
      result[output_index][facet_index] +=
          correction_factors[input_index][facet_index] * weights_per_channel[input_index];
    }
  }
  for (size_t output_index = 0; output_index != output_channels; ++output_index) {
    const double normalization_factor =
        weight_sums[output_index] == 0.0 ? 0.0 : 1.0 / weight_sums[output_index];
    for (double& facet_factor : result[output_index]) {
      facet_factor *= normalization_factor;
    }
  }
  return result;
}

}  // namespace

std::vector<ComponentListWriter::PolarizationSlot> ComponentListWriter::GetPolarizationSlots()
    const {
  std::vector<PolarizationSlot> slots;
  // All channel groups have the same polarization layout, so the first one
  // is representative. A complex polarization (XY) is stored as two
  // consecutive entries with the same polarization: real, then imaginary.
  for (const radler::WorkTableEntry* entry : deconvolution_table_->OriginalGroups().front()) {
    const bool is_imaginary = !slots.empty() && slots.back().polarization == entry->polarization;
    slots.push_back({entry->polarization, is_imaginary});
  }
  return slots;
}

void ComponentListWriter::WritePerPolarization(
    const radler::Radler& deconvolution, const std::string& suffix, bool only_scalar_correctable,
    const std::function<void(radler::ComponentList&)>& correct, long double phase_centre_ra,
    long double phase_centre_dec, long double l_shift, long double m_shift) const {
  const std::vector<PolarizationSlot> slots = GetPolarizationSlots();
  radler::ComponentList full_list = deconvolution.GetComponentList();
  if (slots.size() == 1) {
    // Single polarization: no splitting needed, keep the original filename.
    correct(full_list);
    full_list.WriteSources(deconvolution, settings_.prefix_name + suffix, settings_.pixel_scale_x,
                           settings_.pixel_scale_y, phase_centre_ra, phase_centre_dec, l_shift,
                           m_shift);
    return;
  }
  for (size_t index = 0; index != slots.size(); ++index) {
    const PolarizationSlot& slot = slots[index];
    const std::string name = ToShortString(slot.polarization) + (slot.is_imaginary ? "i" : "");
    // A Stokes I beam correction factor is only a valid (approximate)
    // correction for Stokes I and the pseudo-Stokes I polarizations. This is
    // the same restriction that applies to single-polarization source lists.
    const bool is_scalar_correctable = slot.polarization == aocommon::Polarization::StokesI ||
                                       slot.polarization == aocommon::Polarization::XX ||
                                       slot.polarization == aocommon::Polarization::YY ||
                                       slot.polarization == aocommon::Polarization::RR ||
                                       slot.polarization == aocommon::Polarization::LL;
    if (only_scalar_correctable && !is_scalar_correctable) {
      Logger::Warn << "Not writing " << suffix << " source list for polarization " << name
                   << ": the beam can only be corrected for Stokes I, XX, YY, RR or LL.\n";
      continue;
    }
    radler::ComponentList list = full_list.ExtractPolarization(index, slots.size());
    correct(list);
    const std::string filename = settings_.prefix_name + "-" + name + suffix;
    Logger::Debug << "Writing source list " << filename << '\n';
    list.WriteSources(deconvolution, filename, settings_.pixel_scale_x, settings_.pixel_scale_y,
                      phase_centre_ra, phase_centre_dec, l_shift, m_shift);
  }
}

void ComponentListWriter::SaveSourceList(const radler::Radler& deconvolution,
                                         long double phase_centre_ra, long double phase_centre_dec,
                                         long double l_shift, long double m_shift) const {
  WritePerPolarization(
      deconvolution, "-sources.txt", false, [](radler::ComponentList&) {}, phase_centre_ra,
      phase_centre_dec, l_shift, m_shift);
}

void ComponentListWriter::SavePbCorrectedSourceList(const radler::Radler& deconvolution,
                                                    long double phase_centre_ra,
                                                    long double phase_centre_dec,
                                                    long double l_shift,
                                                    long double m_shift) const {
  const auto correct = [&](radler::ComponentList& list) {
    if (settings_.deconvolution_channel_count == 0 ||
        settings_.deconvolution_channel_count == deconvolution_table_->OriginalGroups().size()) {
      // No beam averaging is required
      for (const radler::WorkTable::Group& channel_group : deconvolution_table_->OriginalGroups()) {
        CorrectChannelForPrimaryBeam(list, *channel_group.front());
      }
    } else {
      for (size_t ch = 0; ch != settings_.deconvolution_channel_count; ++ch) {
        Logger::Debug << "Correcting source list of channel " << ch << " for averaged beam\n";
        PrimaryBeamImageSet beam_images = LoadAveragePrimaryBeam(ch);
        beam_images.CorrectComponentList(list, ch);
      }
    }
  };
  WritePerPolarization(deconvolution, "-sources-pb.txt", true, correct, phase_centre_ra,
                       phase_centre_dec, l_shift, m_shift);
}

std::vector<std::vector<double>> GetFacetPbCorrectionMap(
    std::span<const OutputChannelInfo> channel_infos) {
  std::vector<std::vector<double>> result;
  for (const OutputChannelInfo& channel_info : channel_infos) {
    std::vector<double>& channel_values = result.emplace_back();
    channel_values.reserve(channel_info.averageFacetCorrection.size());
    for (const AverageCorrection& correction : channel_info.averageFacetCorrection) {
      const double stokes_i = correction.GetStokesIValue();
      channel_values.emplace_back(stokes_i != 0.0 ? 1.0 / stokes_i : 0.0);
    }
  }
  return result;
}

void ComponentListWriter::SaveFacetPbCorrectedSourceList(
    const radler::Radler& deconvolution, const std::vector<std::vector<double>>& correction_factors,
    std::span<const double> weights_per_channel, const ImagingTable& imaging_table,
    long double phase_centre_ra, long double phase_centre_dec, long double l_shift,
    long double m_shift) const {
  // Make a list of the facets
  const size_t n_facets = imaging_table.FacetCount();
  std::vector<const schaapcommon::facets::Facet*> facets;
  facets.reserve(n_facets);
  for (size_t facet_index = 0; facet_index != n_facets; ++facet_index) {
    const ImagingTable table = imaging_table.GetFacet(facet_index);
    facets.emplace_back(table.Front().facet.get());
  }

  // Correct all sources of a (single polarization) list for their facet correction
  const auto correct = [&](radler::ComponentList& component_list) {
    assert(component_list.NFrequencies() > 0);
    assert(correction_factors.size() >= component_list.NFrequencies());

    std::vector<std::vector<double>> averaged_factors;
    if (correction_factors.size() > component_list.NFrequencies()) {
      averaged_factors = AverageCorrectionFactors(correction_factors, weights_per_channel,
                                                  component_list.NFrequencies());
    } else {
      averaged_factors = correction_factors;
    }

    const size_t n_channels = averaged_factors.size();
    for (size_t scale_index = 0; scale_index != component_list.NScales(); ++scale_index) {
      const aocommon::UVector<radler::ComponentList::Position>& positions =
          component_list.GetPositions(scale_index);
      size_t previous_facet = 0;
      for (size_t position_index = 0; position_index != positions.size(); ++position_index) {
        const schaapcommon::facets::PixelPosition pos(positions[position_index].x,
                                                      positions[position_index].y);
        const size_t facet_index = schaapcommon::facets::FindFacet(facets, pos, previous_facet);
        if (facet_index < facets.size()) {
          previous_facet = facet_index;

          for (size_t channel_index = 0; channel_index != n_channels; ++channel_index) {
            const double correction_factor =
                std::sqrt(averaged_factors[channel_index][facet_index]);
            component_list.MultiplyScaleComponent(scale_index, position_index, channel_index,
                                                  correction_factor);
          }
        } else {
          for (size_t channel_index = 0; channel_index != n_channels; ++channel_index) {
            // A source could be outside a facet if it is e.g. in the feathering boundary. In this
            // case, it is best to remove the source as we have no way of correcting it to a
            // physical flux density.
            const double correction_factor = 0.0;
            component_list.MultiplyScaleComponent(scale_index, position_index, channel_index,
                                                  correction_factor);
          }
        }
      }
    }
  };
  WritePerPolarization(deconvolution, "-sources-fpb.txt", true, correct, phase_centre_ra,
                       phase_centre_dec, l_shift, m_shift);
}

void ComponentListWriter::CorrectChannelForPrimaryBeam(radler::ComponentList& list,
                                                       const radler::WorkTableEntry& entry) const {
  Logger::Debug << "Correcting source list of channel " << entry.original_channel_index
                << " for beam\n";
  ImageFilename filename(entry.original_channel_index, entry.original_interval_index);
  filename.SetPolarization(entry.polarization);
  PrimaryBeam beam(settings_);
  PrimaryBeamImageSet beam_images = beam.LoadStokesI(filename);
  beam_images.CorrectComponentList(list, entry.original_channel_index);
}

PrimaryBeamImageSet ComponentListWriter::LoadAveragePrimaryBeam(size_t image_index) const {
  Logger::Debug << "Averaging beam for deconvolution channel " << image_index << "\n";

  PrimaryBeamImageSet beam_images;

  aocommon::Image scratch(settings_.trimmed_image_width, settings_.trimmed_image_height);
  size_t deconvolution_channels = settings_.deconvolution_channel_count;

  /// TODO : use real weights of images
  size_t count = 0;
  PrimaryBeam beam(settings_);
  const std::vector<radler::WorkTable::Group>& channel_groups =
      deconvolution_table_->OriginalGroups();
  for (size_t channel_index = 0; channel_index != channel_groups.size(); ++channel_index) {
    size_t current_image_index = (channel_index * deconvolution_channels) / channel_groups.size();
    if (current_image_index == image_index) {
      const radler::WorkTableEntry& e = *channel_groups[channel_index].front();
      Logger::Debug << "Adding beam at " << e.CentralFrequency() * 1e-6 << " MHz\n";
      ImageFilename filename(e.original_channel_index, e.original_interval_index);

      if (count == 0) {
        beam_images = beam.LoadStokesI(filename);
      } else {
        beam_images += beam.LoadStokesI(filename);
      }
      count++;
    }
  }
  beam_images *= 1.0 / count;
  return beam_images;
}

}  // namespace wsclean
