#include "inmemoryreordering.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <tuple>

#include <casacore/ms/MeasurementSets/MeasurementSet.h>

#include <aocommon/banddata.h>
#include <aocommon/logger.h>

#include <schaapcommon/reordering/reordering.h>

#include "../interface/inmemoryms.h"
#include "../main/settings.h"
#include "../msproviders/operations.h"

using aocommon::Polarization;
using aocommon::PolarizationEnum;
using aocommon::VectorMap;

using schaapcommon::reordering::ChannelRange;
using schaapcommon::reordering::ExtractData;
using schaapcommon::reordering::ExtractWeights;

namespace wsclean {
namespace {

struct BaselineKey {
  uint32_t antenna1;
  uint32_t antenna2;
  uint32_t data_desc_id;
  uint32_t field_id;

  bool operator<(const BaselineKey& rhs) const {
    return std::tie(antenna1, antenna2, data_desc_id, field_id) <
           std::tie(rhs.antenna1, rhs.antenna2, rhs.data_desc_id, rhs.field_id);
  }
};

struct AveragingBuffer {
  size_t averaging_factor = 1;
  bool averaging_factor_initialized = false;
  size_t count = 0;
  InMemoryRow metadata;
  std::array<double, 3> weighted_uvw{0.0, 0.0, 0.0};
  double weighted_time = 0.0;
  double summed_weight = 0.0;
  double unweighted_time = 0.0;

  void Add(InMemoryRow&& row) {
    const bool is_first_row = count == 0;
    if (is_first_row) metadata = std::move(row);

    double row_weight_sum = 0.0;
    for (size_t i = 0; i != metadata.data.size(); ++i) {
      const float weight = is_first_row ? metadata.weights[i] : row.weights[i];
      const std::complex<float>& value = is_first_row ? metadata.data[i] : row.data[i];
      if (weight != 0.0f && std::isfinite(value.real()) && std::isfinite(value.imag())) {
        if (is_first_row) {
          metadata.data[i] = value * weight;
        } else {
          metadata.data[i] += value * weight;
          metadata.weights[i] += weight;
        }
        row_weight_sum += weight;
      } else if (is_first_row) {
        metadata.data[i] = 0.0f;
        metadata.weights[i] = 0.0f;
      }
    }

    if (!metadata.data.empty()) {
      row_weight_sum /= metadata.data.size();
    }
    const InMemoryRow& row_metadata = is_first_row ? metadata : row;
    for (size_t i = 0; i != 3; ++i) {
      weighted_uvw[i] += row_metadata.uvw[i] * row_weight_sum;
    }
    weighted_time += row_metadata.time * row_weight_sum;
    summed_weight += row_weight_sum;
    unweighted_time = row_metadata.time;
    if (!is_first_row) {
      row = InMemoryRow();
    }
    ++count;
  }

  InMemoryRow Get(double constant_interval) {
    for (size_t i = 0; i != metadata.data.size(); ++i) {
      if (metadata.weights[i] == 0.0f) {
        metadata.data[i] = 0.0f;
      } else {
        metadata.data[i] /= metadata.weights[i];
      }
    }

    if (summed_weight == 0.0) {
      metadata.uvw = {0.0, 0.0, 0.0};
      metadata.time = unweighted_time;
    } else {
      for (size_t i = 0; i != 3; ++i) metadata.uvw[i] = weighted_uvw[i] / summed_weight;
      metadata.time = weighted_time / summed_weight;
    }
    metadata.interval = constant_interval * count;
    return std::move(metadata);
  }

  void Reset() {
    count = 0;
    metadata = {};
    weighted_uvw = {0.0, 0.0, 0.0};
    weighted_time = 0.0;
    summed_weight = 0.0;
    unweighted_time = 0.0;
  }
};

void ApplyBaselineDependentAveraging(InMemoryMs& data, double n_wavelengths) {
  if (data.rows.empty()) return;

  const double constant_interval = data.rows.front().interval;
  const double gap_factor = 1.5;
  std::map<BaselineKey, AveragingBuffer> buffers;
  size_t row_count = 0;
  std::vector<InMemoryRow> averaged_rows;
  averaged_rows.reserve(data.rows.size());

  const auto flush_buffers = [&]() {
    for (auto& [key, buffer] : buffers) {
      if (buffer.count != 0) {
        averaged_rows.emplace_back(buffer.Get(constant_interval));
        buffer.Reset();
      }
    }
  };

  bool have_previous_time = false;
  double previous_time = 0.0;
  size_t min_averaging_factor = std::numeric_limits<size_t>::max();
  size_t max_averaging_factor = 0;

  for (InMemoryRow& row : data.rows) {
    if (have_previous_time && constant_interval > 0.0 &&
        row.time - previous_time > gap_factor * constant_interval) {
      flush_buffers();
    }
    previous_time = row.time;
    have_previous_time = true;

    const BaselineKey key{row.antenna1, row.antenna2, row.data_desc_id, row.field_id};
    AveragingBuffer& buffer = buffers[key];
    if (!buffer.averaging_factor_initialized) {
      const double u = row.uvw[0];
      const double v = row.uvw[1];
      const double w = row.uvw[2];
      const double baseline_length = std::sqrt(u * u + v * v + w * w);
      const double wavelength = data.bands[row.data_desc_id].SmallestWavelength();
      if (baseline_length != 0.0 && constant_interval != 0.0) {
        constexpr double kSecondsPerDay = 24.0 * 60.0 * 60.0;
        const double wavelengths_per_integration =
            2.0 * M_PI * baseline_length * constant_interval / (wavelength * kSecondsPerDay);
        buffer.averaging_factor =
            std::max<size_t>(std::floor(n_wavelengths / wavelengths_per_integration), 1);
      }
      if (row.antenna1 != row.antenna2) {
        min_averaging_factor = std::min(min_averaging_factor, buffer.averaging_factor);
        max_averaging_factor = std::max(max_averaging_factor, buffer.averaging_factor);
      }
      buffer.averaging_factor_initialized = true;
    }

    ++row_count;
    if (buffer.averaging_factor == 1) {
      averaged_rows.emplace_back(std::move(row));
    } else {
      buffer.Add(std::move(row));
      if (buffer.count == buffer.averaging_factor) {
        averaged_rows.emplace_back(buffer.Get(constant_interval));
        buffer.Reset();
      }
    }
  }
  flush_buffers();

  if (min_averaging_factor != std::numeric_limits<size_t>::max()) {
    aocommon::Logger::Info << "Averaging factor for longest baseline: " << min_averaging_factor
                           << "x . For the shortest: " << max_averaging_factor << "x\n";
  }
  if (row_count != 0) {
    aocommon::Logger::Info << "Baseline averaging reduced the number of rows to "
                           << 0.1 * std::round(averaged_rows.size() * 1000.0 / row_count) << "%.\n";
  }
  data.rows = std::move(averaged_rows);
}

std::shared_ptr<InMemoryInfo> GetInMemoryInfo(InMemoryMs& data) {
  std::shared_ptr<InMemoryInfo> meta_data = std::make_shared<InMemoryInfo>();
  meta_data->antenna_names = std::move(data.antenna_names);
  meta_data->has_frequency_bda = data.has_frequency_bda;
  meta_data->observation_info.fieldName = data.field_name;
  meta_data->observation_info.observer = data.observer;
  meta_data->observation_info.phaseCentreDec = data.phase_centre_dec;
  meta_data->observation_info.phaseCentreRA = data.phase_centre_ra;
  meta_data->observation_info.telescopeName = data.telescope_name;
  meta_data->start_time = data.start_time;
  return meta_data;
}

}  // namespace

InMemoryHandle ReorderInMemory(InMemoryMs&& data,
                               const std::vector<VectorMap<ChannelRange>>& channels,
                               const std::string& data_column_name,
                               const std::string& model_column_name, bool set_model_to_zero,
                               const Settings& settings) {
  if (settings.baseline_dependent_averaging_in_wavelengths != 0.0) {
    ApplyBaselineDependentAveraging(data, settings.baseline_dependent_averaging_in_wavelengths);
  }

  InMemoryHandle result;

  // Make a list of the independent output polarizations. Note that this list
  // may have Instrumental or DiagonalInstrumental values in them that expand
  // to multiple correlations per output part.
  std::set<PolarizationEnum> output_polarizations;
  for (PolarizationEnum p : settings.polarizations) {
    output_polarizations.emplace(settings.GetProviderPolarization(p));
  }

  std::shared_ptr<InMemoryInfo> info = GetInMemoryInfo(data);

  const size_t n_provider_correlations =
      Polarization::GetVisibilityCount(*output_polarizations.begin());
  const std::set<PolarizationEnum> input_polarizations(data.polarizations.begin(),
                                                       data.polarizations.end());
  const size_t max_n_flags = input_polarizations.size() * data.bands.MaxBandChannels();
  std::unique_ptr<bool[]> flag_buffer(std::make_unique<bool[]>(max_n_flags));
  std::fill_n(flag_buffer.get(), max_n_flags, false);

  std::shared_ptr<std::vector<MSProvider::MetaData>> row_meta_data =
      std::make_shared<std::vector<MSProvider::MetaData>>();

  const std::vector<aocommon::MultiBandData> bands_per_part =
      MakeSelectedBands(data.bands, channels);

  for (size_t output_channel = 0; output_channel != channels.size(); ++output_channel) {
    for (aocommon::PolarizationEnum out_polarization : output_polarizations) {
      InMemoryPart& part_data = result.GetPart(out_polarization, output_channel);

      part_data.info = info;
      part_data.meta_data = row_meta_data;
      part_data.is_regular = bands_per_part[output_channel].BandCount() == 1;
      part_data.polarization = out_polarization;
      part_data.selected_bands = bands_per_part[output_channel];
      part_data.description = "Output channel " + std::to_string(output_channel) +
                              ", polarization " + Polarization::TypeToFullString(out_polarization);
    }
  }

  for (const InMemoryRow& row : data.rows) {
    MSProvider::MetaData& meta_data = row_meta_data->emplace_back();
    meta_data.antenna1 = row.antenna1;
    meta_data.antenna2 = row.antenna2;
    meta_data.data_desc_id = row.data_desc_id;
    meta_data.field_id = row.field_id;
    meta_data.time = row.time;
    meta_data.interval = row.interval;
    meta_data.u_in_m = row.uvw[0];
    meta_data.v_in_m = row.uvw[1];
    meta_data.w_in_m = row.uvw[2];

    for (size_t output_channel = 0; output_channel != channels.size(); ++output_channel) {
      const VectorMap<ChannelRange>& ranges = channels[output_channel];
      if (ContainsDataDescId(ranges, row.data_desc_id)) {
        for (aocommon::PolarizationEnum out_polarization : output_polarizations) {
          InMemoryPart& part_data = result.GetPart(out_polarization, output_channel);
          InMemoryPartRow& part_row = part_data.rows.emplace_back();

          const size_t part_start_ch = ranges[row.data_desc_id].start;
          const size_t part_end_ch = ranges[row.data_desc_id].end;
          const size_t n_channels = part_end_ch - part_start_ch;
          part_row.data_model_weights = InMemoryPartRow::DataModelWeightsArray(
              n_provider_correlations * n_channels, aocommon::kSkipInitialization);
          if (set_model_to_zero) {
            std::fill(part_row.Model().begin(), part_row.Model().end(), 0.0f);
          }
          ExtractData(part_row.Data().data(), part_start_ch, part_end_ch, input_polarizations,
                      row.data.data(), out_polarization);
          ExtractWeights(part_row.Weights().data(), part_start_ch, part_end_ch, input_polarizations,
                         row.data.data(), row.weights.data(), flag_buffer.get(), out_polarization);
        }
      }
    }
  }

  return result;
}

}  // namespace wsclean
