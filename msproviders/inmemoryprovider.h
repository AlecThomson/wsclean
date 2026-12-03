#ifndef WSCLEAN_MSPROVIDERS_IN_MEMORY_PROVIDER_H_
#define WSCLEAN_MSPROVIDERS_IN_MEMORY_PROVIDER_H_

#include "msprovider.h"
#include "synchronizedms.h"

#include "../structures/inmemorypart.h"

namespace wsclean {

class InMemoryProvider final : public MSProvider {
 public:
  /**
   * The @p path_if_available can be set if the in-memory disk belongs to a measurement on disk, so
   * that it can be used for tasks that need the measurement set (e.g. calculating the beam). It can
   * be left empty otherwise.
   */
  InMemoryProvider(InMemoryPart& data, const std::string& path_if_available)
      : data_(data), output_iterator_(data_.rows.begin()), path_(path_if_available) {}

  std::string PartDescription() const override { return data_.description; }

  void NextOutputRow() override { ++output_iterator_; }

  void ResetWritePosition() override { output_iterator_ = data_.rows.begin(); }

  void WriteModel(const std::complex<float>* buffer, bool add) override {
    std::span<std::complex<float>> model_data = output_iterator_->Model();
    if (add) {
      for (size_t i = 0; i != model_data.size(); ++i) {
        model_data[i] += buffer[i];
      }
    } else {
      std::copy_n(buffer, model_data.size(), model_data.begin());
    }
  }

  void ReopenRW() override {}

  double StartTime() override { return data_.info->start_time; }

  aocommon::PolarizationEnum Polarization() override { return data_.polarization; }

  size_t NMaxChannels() override { return data_.selected_bands.MaxBandChannels(); }

  bool IsRegular() const override { return data_.is_regular; }

  bool HasFrequencyBda() const override { return data_.info->has_frequency_bda; }

  size_t NAntennas() override { return data_.info->antenna_names.size(); }

  size_t NPolarizations() override {
    return aocommon::Polarization::GetVisibilityCount(data_.polarization);
  }

  size_t NRows() override { return data_.rows.size(); }

  ObservationInfo GetObservationInfo() override { return data_.info->observation_info; }

  std::vector<std::string> GetAntennaNames() override { return data_.info->antenna_names; }

  const aocommon::MultiBandData& SelectedBands() override { return data_.selected_bands; }

  std::unique_ptr<MSReader> MakeReader() override;

  std::optional<SynchronizedMS> MsIfAvailable() override {
    if (path_.empty())
      return {};
    else
      return SynchronizedMS(path_);
  }

 public:
  InMemoryPart& data_;
  std::vector<InMemoryPartRow>::iterator output_iterator_;
  const std::string path_;
};

}  // namespace wsclean

#endif
