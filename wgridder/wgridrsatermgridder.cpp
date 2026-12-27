#include "wgridrsatermgridder.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include <EveryBeam/aterms/atermbase.h>

#include <aocommon/constants.h>
#include <aocommon/coordinatesystem.h>
#include <aocommon/logger.h>
#include <aocommon/uvector.h>

#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/tables/Tables/ScalarColumn.h>

#include "../gridding/atermmaker.h"
#include "../idg/averagebeam.h"
#include "../msproviders/msprovider.h"
#include "../msproviders/msreaders/timestepbufferreader.h"
#include "../msproviders/timestepbuffer.h"

using aocommon::Image;
using aocommon::Logger;

namespace wsclean {
namespace {

/// XX and YY, or RR and LL.
constexpr size_t kNCorrelations = 2;
/// Elements of a Jones matrix.
constexpr size_t kNElements = 4;
/// The GPU holds all a-terms of a chunk at once.
constexpr size_t kMaxATermMemory = size_t{1} << 30;
/// Beyond this accuracy, single precision may not be enough with a-terms.
constexpr double kDoublePrecisionAccuracy = 0.99e-4;

std::vector<double> ChannelFrequencies(const aocommon::BandData& band) {
  return {band.begin(), band.end()};
}

/// The band of regular data, or nothing if there is no data.
const aocommon::BandData* RegularBand(const MsProviderCollection::MsData& ms_data) {
  if (ms_data.max_baseline_in_m == 0.0) return nullptr;
  if (!ms_data.ms_provider->IsRegular()) {
    throw std::runtime_error("The wgridrs gridder can not apply a-terms to irregular data yet");
  }
  return &*ms_data.ms_provider->SelectedBands().begin();
}

double MaxDishDiameter(MSProvider& ms_provider) {
  std::optional<SynchronizedMS> ms = ms_provider.MsIfAvailable();
  if (!ms) throw std::runtime_error("Gridding with a-terms requires an on-disk measurement set");
  const casacore::ScalarColumn<double> column((*ms)->antenna(), "DISH_DIAMETER");
  const casacore::Vector<double> diameters = column.getColumn();
  return *std::max_element(diameters.begin(), diameters.end());
}

/// Calls function(index, image_index) for every pixel, where the y axis varies
/// fastest in the first and the x axis in the second index.
template <typename Function>
void ForEachPixel(const wgridrs::Image& geometry, Function function) {
  const auto [width, height] = geometry.size;
  for (size_t x = 0; x != width; ++x) {
    for (size_t y = 0; y != height; ++y) function(x * height + y, y * width + x);
  }
}

}  // namespace

struct WgridrsATermGridder::Chunk {
  double extent;
  std::vector<double> uvw;
  std::vector<size_t> set_of_row;
  std::vector<size_t> stations_of_row;
  /// The matrices, with the axes set, station, x and y.
  std::vector<std::complex<float>> responses;
  size_t n_stations;
  // Only for inversion:
  std::vector<std::complex<float>> visibilities;
  aocommon::UVector<bool> mask;
  std::vector<double> weight_of_row;

  size_t NRows() const { return set_of_row.size(); }

  wgridrs::ATerms ATerms() const {
    return {responses, n_stations, set_of_row, stations_of_row, extent};
  }
};

class WgridrsATermGridder::ATermSets {
 public:
  ATermSets(const WgridrsATermGridder& gridder, const MsProviderCollection::MsData& ms_data,
            const aocommon::BandData& band)
      : extent_(gridder.ATermExtent(ms_data, band)),
        frequency_(band.CentreFrequency()),
        raster_(wgridrs::raster(gridder.geometry_, extent_)),
        n_stations_(ms_data.ms_provider->NAntennas()),
        buffer_(n_stations_ * raster_.size[0] * raster_.size[1] * kNElements),
        uvws_(n_stations_ * 3, 0.0) {
    aocommon::CoordinateSystem system;
    system.width = raster_.size[0];
    system.height = raster_.size[1];
    system.ra = gridder.PhaseCentreRA();
    system.dec = gridder.PhaseCentreDec();
    system.dl = raster_.pixel_size[0];
    system.dm = raster_.pixel_size[1];
    system.l_shift = -raster_.centre[0];
    system.m_shift = raster_.centre[1];
    maker_ = MakeATermMaker(gridder.GetSettings(), *ms_data.ms_provider, system);
    Logger::Debug << "A-terms are evaluated in " << raster_.size[0] << " x " << raster_.size[1]
                  << " directions, for an extent of " << extent_ << " wavelengths.\n";
  }

  /// Whether the chunk can hold the a-terms that a row with this time may need.
  bool HasSpace(const Chunk& chunk, double time) const {
    const size_t bytes = (chunk.responses.size() + buffer_.size()) * sizeof(std::complex<float>);
    return time_ == time || chunk.NRows() == 0 || bytes <= kMaxATermMemory;
  }

  /// Starts a chunk, with the a-terms that the previous one used last.
  Chunk MakeChunk() const {
    Chunk chunk;
    chunk.extent = extent_;
    chunk.n_stations = n_stations_;
    if (time_) AddSet(chunk);
    return chunk;
  }

  /// Adds the row to the chunk, with new a-terms if its time needs them.
  void AddRow(Chunk& chunk, TimestepBufferReader& reader, const MSProvider::MetaData& metadata) {
    if (time_ != metadata.time) {
      reader.GetUVWsForTimestep(uvws_);
      if (maker_->Calculate(buffer_.data(), metadata.time, frequency_, metadata.field_id,
                            uvws_.data())) {
        AddSet(chunk);
      }
      time_ = metadata.time;
    }
    chunk.uvw.insert(chunk.uvw.end(), {metadata.u_in_m, metadata.v_in_m, metadata.w_in_m});
    chunk.stations_of_row.insert(chunk.stations_of_row.end(),
                                 {metadata.antenna1, metadata.antenna2});
    chunk.set_of_row.push_back(chunk.responses.size() / buffer_.size() - 1);
  }

 private:
  /// Adds the last a-terms. EveryBeam has the axes station, y and x.
  void AddSet(Chunk& chunk) const {
    const size_t set = chunk.responses.size();
    chunk.responses.resize(set + buffer_.size());
    const size_t station_size = buffer_.size() / n_stations_;
    for (size_t station = 0; station != n_stations_; ++station) {
      const std::complex<float>* input = &buffer_[station * station_size];
      std::complex<float>* output = &chunk.responses[set + station * station_size];
      ForEachPixel(raster_, [&](size_t index, size_t image_index) {
        std::copy_n(input + image_index * kNElements, kNElements, output + index * kNElements);
      });
    }
  }

  double extent_;
  double frequency_;
  wgridrs::Image raster_;
  size_t n_stations_;
  std::unique_ptr<everybeam::aterms::ATermBase> maker_;
  aocommon::UVector<std::complex<float>> buffer_;
  aocommon::UVector<double> uvws_;
  std::optional<double> time_;
};

// The centre is (-l_shift, m_shift), because v is flipped, see MakePlan().
WgridrsATermGridder::WgridrsATermGridder(const Settings& settings, const Resources& resources,
                                         MsProviderCollection& ms_provider_collection)
    : MsGridder(settings, ms_provider_collection), resources_(resources), geometry_({}, {}) {
  options_.epsilon = settings.gridder_accuracy;
  options_.threads = resources.NCpus();
  options_.gpu = settings.wgridrs_gpu;
}

WgridrsATermGridder::~WgridrsATermGridder() = default;

double WgridrsATermGridder::ATermExtent(const MsProviderCollection::MsData& ms_data,
                                        const aocommon::BandData& band) const {
  const double kernel_size = GetSettings().aterm_kernel_size;
  if (kernel_size == 0.0) {
    return MaxDishDiameter(*ms_data.ms_provider) * band.HighestFrequency() /
           aocommon::kSpeedOfLight;
  }
  // The kernel size is the full width, in cells of the padded grid.
  const double field = std::max(ImageWidth() * PixelSizeX(), ImageHeight() * PixelSizeY());
  return 0.5 * kernel_size / field;
}

size_t WgridrsATermGridder::MaxRowsInMemory(size_t n_channels) const {
  const wgridrs::Memory memory = GetSettings().gridder_accuracy < kDoublePrecisionAccuracy
                                     ? wgridrs::memory<double>(geometry_, options_)
                                     : wgridrs::memory<float>(geometry_, options_);
  const size_t images = 4 * geometry_.size[0] * geometry_.size[1] * sizeof(double);
  int64_t available = resources_.Memory() - int64_t(memory.fixed + images + kMaxATermMemory);
  if (available < resources_.Memory() / 2) {
    Logger::Warn << "Not enough memory available for doing the gridding: swapping might occur!\n";
    available = resources_.Memory() / 2;
  }
  const size_t per_visibility = memory.per_visibility + sizeof(std::complex<float>) + sizeof(bool);
  const size_t per_row = kNCorrelations * n_channels * per_visibility +
                         sizeof(MSProvider::MetaData) + 5 * sizeof(double) + 3 * sizeof(size_t);
  return std::max<size_t>(available / per_row, 100);
}

template <typename NumT>
wgridrs::Plan<NumT> WgridrsATermGridder::MakePlan(const Chunk& chunk,
                                                  const wgridrs::ATerms& a_terms,
                                                  const std::vector<double>& frequencies,
                                                  const bool* mask) const {
  wgridrs::Baselines baselines(chunk.uvw, frequencies);
  baselines.flip[1] = true;
  wgridrs::Options options = options_;
  options.a_terms = &a_terms;
  options.mask = mask;
  return wgridrs::plan<NumT>(baselines, geometry_, options);
}

void WgridrsATermGridder::StartInversion() {
  geometry_ = {{TrimWidth(), TrimHeight()}, {PixelSizeX(), PixelSizeY()}, {-LShift(), MShift()}};
  image_.assign(TrimWidth() * TrimHeight(), 0.0);
  weights_.assign(TrimWidth() * TrimHeight(), 0.0);
  ResetVisibilityCounters();
}

template <typename NumT>
void WgridrsATermGridder::Grid(const Chunk& chunk, const std::vector<double>& frequencies) {
  const wgridrs::ATerms a_terms = chunk.ATerms();
  std::vector<NumT> image(image_.size());
  wgridrs::grid(MakePlan<NumT>(chunk, a_terms, frequencies, chunk.mask.data()),
                chunk.visibilities.data(), image.data());
  std::vector<NumT> weights(image_.size());
  wgridrs::weight_image(geometry_, a_terms, chunk.weight_of_row, weights);
  for (size_t i = 0; i != image_.size(); ++i) {
    image_[i] += image[i];
    weights_[i] += weights[i];
  }
}

size_t WgridrsATermGridder::GridMeasurementSet(const MsProviderCollection::MsData& ms_data) {
  const aocommon::BandData* band = RegularBand(ms_data);
  if (!band) return 0;
  const std::vector<double> frequencies = ChannelFrequencies(*band);
  const size_t row_size = kNCorrelations * frequencies.size();
  const size_t max_rows = MaxRowsInMemory(frequencies.size());
  ATermSets a_term_sets(*this, ms_data, *band);

  TimestepBuffer timestep_buffer(ms_data.ms_provider, DoSubtractModel());
  std::unique_ptr<MSReader> ms_reader = timestep_buffer.MakeReader();
  TimestepBufferReader& reader = static_cast<TimestepBufferReader&>(*ms_reader);
  aocommon::UVector<std::complex<float>> visibilities(row_size);
  aocommon::UVector<std::complex<float>> model(row_size);
  aocommon::UVector<float> weights(row_size);
  const aocommon::UVector<bool> selection(frequencies.size(), true);

  size_t n_rows = 0;
  while (reader.CurrentRowAvailable()) {
    Logger::Info << "Loading data in memory...\n";
    Chunk chunk = a_term_sets.MakeChunk();
    while (reader.CurrentRowAvailable() && chunk.NRows() < max_rows) {
      MSProvider::MetaData metadata;
      reader.ReadMeta(metadata);
      if (!a_term_sets.HasSpace(chunk, metadata.time)) break;
      InversionRow row;
      row.uvw[0] = metadata.u_in_m;
      row.uvw[1] = metadata.v_in_m;
      row.uvw[2] = metadata.w_in_m;
      row.interval = metadata.interval;
      row.data = visibilities.data();
      GetInstrumentalVisibilities<kNCorrelations, 2>(reader, ms_data.antenna_names.size(), row,
                                                     weights.data(), model.data(), selection.data(),
                                                     metadata);
      a_term_sets.AddRow(chunk, reader, metadata);
      chunk.visibilities.insert(chunk.visibilities.end(), visibilities.begin(), visibilities.end());
      double weight_sums[kNCorrelations] = {};
      for (size_t i = 0; i != row_size; ++i) {
        chunk.mask.push_back(weights[i] > 0.0f);
        weight_sums[i % kNCorrelations] += weights[i];
      }
      chunk.weight_of_row.insert(chunk.weight_of_row.end(), std::begin(weight_sums),
                                 std::end(weight_sums));
      reader.NextInputRow();
    }

    Logger::Info << "Gridding " << chunk.NRows() << " rows with a-terms...\n";
    if (options_.epsilon < kDoublePrecisionAccuracy) {
      Grid<double>(chunk, frequencies);
    } else {
      Grid<float>(chunk, frequencies);
    }
    n_rows += chunk.NRows();
  }
  return n_rows;
}

void WgridrsATermGridder::FinishInversion() {
  // The images are only accurate relative to their maximum, so dividing by
  // smaller weights, such as those in the nulls of a beam, amplifies errors.
  const double minimum = options_.epsilon * *std::max_element(weights_.begin(), weights_.end());
  for (double& weight : weights_) weight = std::max(weight, minimum);

  // Dividing by the square root of the weights gives uniform noise. Dividing by
  // that of the centre scales the scalar beam to one there.
  const double centre = weights_[TrimWidth() / 2 * TrimHeight() + TrimHeight() / 2];
  result_ = Image(TrimWidth(), TrimHeight(), 0.0f);
  auto scalar_beam = std::make_shared<std::vector<float>>(image_.size(), 0.0f);
  if (minimum > 0.0) {
    ForEachPixel(geometry_, [&](size_t index, size_t image_index) {
      result_[image_index] = image_[index] / std::sqrt(weights_[index] * centre);
      (*scalar_beam)[image_index] = std::sqrt(weights_[index] / centre);
    });
  }
  image_.clear();
  weights_.clear();
  average_beam_ = std::make_unique<AverageBeam>();
  average_beam_->SetScalarBeam(scalar_beam, TrimWidth(), TrimHeight());
}

void WgridrsATermGridder::StartPredict(std::vector<Image>&& images) {
  geometry_ = {{TrimWidth(), TrimHeight()}, {PixelSizeX(), PixelSizeY()}, {-LShift(), MShift()}};
  image_.resize(TrimWidth() * TrimHeight());
  const std::vector<float>* beam =
      average_beam_ && !average_beam_->Empty() ? average_beam_->ScalarBeam().get() : nullptr;
  ForEachPixel(geometry_, [&](size_t index, size_t image_index) {
    const double value = images[0][image_index];
    const double scale = beam ? (*beam)[image_index] : 1.0;
    image_[index] = scale == 0.0 ? 0.0 : value / scale;
  });
  images[0].Reset();
}

template <typename NumT>
std::vector<std::complex<float>> WgridrsATermGridder::Predict(
    const Chunk& chunk, const std::vector<double>& frequencies) const {
  const wgridrs::ATerms a_terms = chunk.ATerms();
  const std::vector<NumT> image(image_.begin(), image_.end());
  const wgridrs::Plan<NumT> plan = MakePlan<NumT>(chunk, a_terms, frequencies, nullptr);
  std::vector<std::complex<float>> visibilities(plan.visibilities);
  wgridrs::degrid(plan, image.data(), visibilities.data());
  return visibilities;
}

size_t WgridrsATermGridder::PredictMeasurementSet(const MsProviderCollection::MsData& ms_data) {
  const aocommon::BandData* band = RegularBand(ms_data);
  if (!band) return 0;
  ms_data.ms_provider->ReopenRW();
  const std::vector<double> frequencies = ChannelFrequencies(*band);
  const size_t row_size = kNCorrelations * frequencies.size();
  const size_t max_rows = MaxRowsInMemory(frequencies.size());
  ATermSets a_term_sets(*this, ms_data, *band);

  TimestepBuffer timestep_buffer(ms_data.ms_provider, false);
  std::unique_ptr<MSReader> ms_reader = timestep_buffer.MakeReader();
  TimestepBufferReader& reader = static_cast<TimestepBufferReader&>(*ms_reader);

  size_t n_rows = 0;
  while (reader.CurrentRowAvailable()) {
    Logger::Info << "Loading metadata...\n";
    Chunk chunk = a_term_sets.MakeChunk();
    std::vector<MSProvider::MetaData> metadatas;
    while (reader.CurrentRowAvailable() && chunk.NRows() < max_rows) {
      MSProvider::MetaData metadata;
      reader.ReadMeta(metadata);
      if (!a_term_sets.HasSpace(chunk, metadata.time)) break;
      a_term_sets.AddRow(chunk, reader, metadata);
      metadatas.push_back(metadata);
      reader.NextInputRow();
    }

    Logger::Info << "Predicting " << chunk.NRows() << " rows with a-terms...\n";
    std::vector<std::complex<float>> visibilities = options_.epsilon < kDoublePrecisionAccuracy
                                                        ? Predict<double>(chunk, frequencies)
                                                        : Predict<float>(chunk, frequencies);
    Logger::Info << "Writing...\n";
    for (size_t row = 0; row != chunk.NRows(); ++row) {
      const MSProvider::MetaData& metadata = metadatas[row];
      WriteInstrumentalVisibilities(*ms_data.ms_provider, ms_data.antenna_names.size(),
                                    metadata.data_desc_id, &visibilities[row * row_size],
                                    &chunk.uvw[3 * row], metadata.interval, metadata.field_id,
                                    metadata.antenna1, metadata.antenna2, metadata.time);
    }
    n_rows += chunk.NRows();
  }
  return n_rows;
}

void WgridrsATermGridder::SetAverageBeam(std::unique_ptr<AverageBeam> average_beam) {
  average_beam_ = std::move(average_beam);
}

std::unique_ptr<AverageBeam> WgridrsATermGridder::ReleaseAverageBeam() {
  return std::move(average_beam_);
}

}  // namespace wsclean
