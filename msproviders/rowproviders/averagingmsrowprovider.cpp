#include "averagingmsrowprovider.h"

#include <aocommon/logger.h>
#include <aocommon/multibanddata.h>

#include <casacore/tables/Tables/ArrayColumn.h>

using aocommon::Logger;

namespace wsclean {

namespace {
template <typename ArrayT>
void copyAndResize(const ArrayT& source, ArrayT& destination) {
  destination.resize(source.shape());
  const size_t bufferSize = source.shape()[0] * source.shape()[1];
  std::copy_n(source.data(), bufferSize, destination.data());
}
}  // namespace

AveragingMSRowProvider::AveragingMSRowProvider(
    double nWavelengthsAveraging, const std::string& msPath,
    const schaapcommon::reordering::MSSelection& selection,
    const aocommon::VectorSet<size_t>& selectedDataDescIds, size_t fieldId,
    const std::string& dataColumnName, const std::string& modelColumnName, bool requireModel)
    : MSRowProvider(msPath, selection, selectedDataDescIds, dataColumnName, modelColumnName,
                    requireModel),
      _fieldId(fieldId) {
  casacore::MSAntenna antennaTable(Ms().antenna());
  _nAntennae = antennaTable.nrow();

  casacore::ArrayColumn<double> positionColumn(
      antennaTable, casacore::MSAntenna::columnName(casacore::MSAntennaEnums::POSITION));
  std::vector<Pos> positions(_nAntennae);

  casacore::Array<double> posArr(casacore::IPosition(1, 3));
  for (size_t i = 0; i != _nAntennae; ++i) {
    positionColumn.get(i, posArr);
    positions[i] = Pos(posArr.data()[0], posArr.data()[1], posArr.data()[2]);
  }

  // dataDescId x ant x ant
  _nElements = selectedDataDescIds.Size() * _nAntennae * _nAntennae;
  _averagingFactors.assign(_nElements, 0.0);
  _buffers.resize(_nElements);
  aocommon::MultiBandData bands(Ms().spectralWindow(), Ms().dataDescription());

  if (Columns().interval.nrow() > 0) constant_interval_ = Columns().interval(0);
  Logger::Debug << "Assuming constant integration time of " << constant_interval_ << " seconds.\n";

  size_t element = 0;
  size_t minAvgFactor = std::numeric_limits<size_t>::max(), maxAvgFactor = 0;
  for (size_t antenna1 = 0; antenna1 != _nAntennae; ++antenna1) {
    const Pos& pos1 = positions[antenna1];
    for (size_t antenna2 = 0; antenna2 != _nAntennae; ++antenna2) {
      const Pos& pos2 = positions[antenna2];
      const double dx = std::get<0>(pos1) - std::get<0>(pos2);
      const double dy = std::get<1>(pos1) - std::get<1>(pos2);
      const double dz = std::get<2>(pos1) - std::get<2>(pos2);
      const double dist = std::sqrt(dx * dx + dy * dy + dz * dz);
      for (size_t data_desc_id : selectedDataDescIds) {
        if (dist == 0.0 || constant_interval_ == 0.0) {
          _averagingFactors[element] = 1;
        } else {
          const aocommon::BandData& band = bands[data_desc_id];
          const double lambda = band.SmallestWavelength();
          const double nWavelengthsPerIntegration =
              2.0 * M_PI * dist * constant_interval_ / (lambda * 24.0 * 60.0 * 60.0);
          _averagingFactors[element] =
              std::max<size_t>(std::floor(nWavelengthsAveraging / nWavelengthsPerIntegration), 1);
          if (antenna1 != antenna2) {
            minAvgFactor = std::min<size_t>(minAvgFactor, _averagingFactors[element]);
            maxAvgFactor = std::max<size_t>(maxAvgFactor, _averagingFactors[element]);
          }
        }
        ++element;
      }
    }
  }
  Logger::Info << "Averaging factor for longest baseline: " << minAvgFactor
               << " x . For the shortest: " << maxAvgFactor << " x \n";

  _spwIndexToDataDescId.Resize(selectedDataDescIds.Size());
  size_t spw_index = 0;
  for (size_t data_desc_id : selectedDataDescIds) {
    _spwIndexToDataDescId.AlwaysEmplace(spw_index, data_desc_id);
    _dataDescIdToSpwIndex.AlwaysEmplace(data_desc_id, spw_index);
    ++spw_index;
  }

  _averageFactorSum = 0.0;
  _rowCount = 0;
  _averagedRowCount = 0;

  _averagedDataDescId = _currentDataDescId;
  _flushPosition = 0;

  if (!MSRowProvider::AtEnd()) {
    bool timestepAvailable = ProcessCurrentTimestep();
    if (!timestepAvailable) NextRow();
  }
}

bool AveragingMSRowProvider::ProcessCurrentTimestep() {
  // Remember the time of this row before _currentTime is possibly overwritten
  // by the time of an averaged buffer. Used to detect gaps in time.
  previous_time_ = _currentTime;

  MsColumns& columns = Columns();
  const size_t antenna1 = columns.antenna_1(_currentRow);
  const size_t antenna2 = columns.antenna_2(_currentRow);
  _averagedDataDescId = _currentDataDescId;
  _averagedAntenna1Index = antenna1;
  _averagedAntenna2Index = antenna2;

  const size_t spwCount = selectedDataDescIds().Size();
  const size_t elementIndex =
      spwCount * (antenna2 + antenna1 * _nAntennae) + _dataDescIdToSpwIndex[_averagedDataDescId];
  const size_t avgFactor = _averagingFactors[elementIndex];
  _averageFactorSum += avgFactor;
  averaged_interval_ = constant_interval_ * avgFactor;
  ++_rowCount;

  columns.data.get(_currentRow, _currentData, true);
  columns.flag.get(_currentRow, _currentFlags, true);
  getCurrentWeights(_currentWeights, _currentData.shape());
  if (requireModel()) _modelColumn->get(_currentRow, _currentModel, true);

  if (avgFactor == 1)
    return true;
  else {
    const size_t bufferSize = _currentData.shape()[0] * _currentData.shape()[1];
    AveragingBuffer& buffer = _buffers[elementIndex];
    if (!buffer.IsInitialized()) buffer.Initialize(bufferSize, requireModel());

    if (requireModel())
      buffer.AddDataAndModel(bufferSize, _currentData.data(), _currentModel.data(),
                             _currentFlags.data(), _currentWeights.data(), _currentUVWArray.data(),
                             _currentTime);
    else
      buffer.AddData(bufferSize, _currentData.data(), _currentFlags.data(), _currentWeights.data(),
                     _currentUVWArray.data(), _currentTime);

    const bool foundFullBuffer = (buffer.AveragedDataCount() == avgFactor);
    if (foundFullBuffer) {
      if (requireModel())
        buffer.Get(bufferSize, _currentData.data(), _currentModel.data(), _currentFlags.data(),
                   _currentWeights.data(), _currentUVWArray.data(), _currentTime);
      else
        buffer.Get(bufferSize, _currentData.data(), _currentFlags.data(), _currentWeights.data(),
                   _currentUVWArray.data(), _currentTime);
      buffer.Reset(bufferSize);
    }
    return foundFullBuffer;
  }
}

void AveragingMSRowProvider::EmitBuffer(size_t elementIndex) {
  AveragingBuffer& buffer = _buffers[elementIndex];
  const size_t bufferSize = _currentData.shape()[0] * _currentData.shape()[1];
  if (requireModel()) {
    buffer.Get(bufferSize, _currentData.data(), _currentModel.data(), _currentFlags.data(),
               _currentWeights.data(), _currentUVWArray.data(), _currentTime);
  } else {
    buffer.Get(bufferSize, _currentData.data(), _currentFlags.data(), _currentWeights.data(),
               _currentUVWArray.data(), _currentTime);
  }

  const size_t spw_count = selectedDataDescIds().Size();
  // The elementIndex has the form:
  // N_spw * (a2 + a1 * N_ant) + spw ( = N_spw * sub_index + spw ).
  // This decomposes the element index back into a1, a2 and spw:
  const size_t spw_index = elementIndex % spw_count;
  const size_t sub_index = elementIndex / spw_count;
  _averagedAntenna1Index = sub_index / _nAntennae;
  _averagedAntenna2Index = sub_index % _nAntennae;
  _averagedDataDescId = _spwIndexToDataDescId[spw_index];
  averaged_interval_ = constant_interval_ * buffer.AveragedDataCount();
}

bool AveragingMSRowProvider::FlushNextBufferAtGap() {
  while (gap_flush_position_ < _nElements) {
    const size_t elementIndex = gap_flush_position_;
    ++gap_flush_position_;
    AveragingBuffer& buffer = _buffers[elementIndex];
    if (buffer.AveragedDataCount() != 0) {
      EmitBuffer(elementIndex);
      // Start the next bin of this baseline/spw from scratch after the gap.
      buffer.Reset(buffer.Size());
      return true;
    }
  }
  return false;
}

void AveragingMSRowProvider::NextRow() {
  ++_averagedRowCount;

  if (gap_flush_active_) {
    // The partially filled bins from before a gap in time are being emitted
    // one by one.
    if (FlushNextBufferAtGap()) return;

    // All of them have been emitted. Now add the row that follows the gap
    // (MSRowProvider is still positioned on it) to the, now empty, buffers.
    gap_flush_active_ = false;
    _currentTime = deferred_time_;
    std::copy_n(deferred_uvw_, 3, _currentUVWArray.data());
    if (ProcessCurrentTimestep()) return;
  }

  if (!MSRowProvider::AtEnd()) {
    bool foundFullBuffer = false;
    while (!foundFullBuffer) {
      MSRowProvider::NextRow();
      if (MSRowProvider::AtEnd()) break;

      if (IsTimeGap()) {
        // This row is not contiguous with the previous one, so the partially
        // filled bins must not be completed with it. Emit them first and
        // process this row afterwards.
        deferred_time_ = _currentTime;
        std::copy_n(_currentUVWArray.data(), 3, deferred_uvw_);
        gap_flush_position_ = 0;
        if (FlushNextBufferAtGap()) {
          gap_flush_active_ = true;
          return;
        }
        // No partially filled bins, so nothing to flush: continue as normal.
      }

      foundFullBuffer = ProcessCurrentTimestep();
    }
    if (foundFullBuffer) return;
  }

  if (MSRowProvider::AtEnd()) {
    // There might be residual data in the buffers which have to be read out
    AveragingBuffer* buffer = nullptr;
    do {
      buffer = &_buffers[_flushPosition];
      ++_flushPosition;
    } while (buffer->AveragedDataCount() == 0 && _flushPosition < _nElements);

    if (buffer != nullptr && buffer->AveragedDataCount() != 0) {
      EmitBuffer(_flushPosition - 1);
    }
  }
}

void AveragingMSRowProvider::ReadData(MSRowProvider::DataArray& data,
                                      MSRowProvider::FlagArray& flags,
                                      MSRowProvider::WeightArray& weights, double& u, double& v,
                                      double& w, uint32_t& dataDescId, uint32_t& antenna1,
                                      uint32_t& antenna2, uint32_t& fieldId, double& time,
                                      float& interval) {
  copyAndResize(_currentData, data);
  copyAndResize(_currentFlags, flags);
  copyAndResize(_currentWeights, weights);
  u = _currentUVWArray.data()[0];
  v = _currentUVWArray.data()[1];
  w = _currentUVWArray.data()[2];
  dataDescId = _averagedDataDescId;
  antenna1 = _averagedAntenna1Index;
  antenna2 = _averagedAntenna2Index;
  time = _currentTime;
  fieldId = _fieldId;  // TODO multi-fields are not supported
  interval = averaged_interval_;
}

void AveragingMSRowProvider::ReadModel(MSRowProvider::DataArray& model) {
  copyAndResize(_currentModel, model);
}

void AveragingMSRowProvider::OutputStatistics() const {
  if (_rowCount != 0) {
    Logger::Info << "Baseline averaging reduced the number of rows to "
                 << 0.1 * std::round(_averagedRowCount * 1000.0 / _rowCount) << "%.\n";
  }
}

void AveragingMSRowProvider::AveragingBuffer::Initialize(size_t bufferSize, bool includeModel) {
  _modelData.resize(includeModel ? bufferSize : 0);
  Reset(bufferSize);
}

void AveragingMSRowProvider::AveragingBuffer::AddData(size_t n, const std::complex<float>* data,
                                                      const bool* flags, const float* weights,
                                                      const double* uvw, double time) {
  double weightSum = 0.0;
  for (size_t i = 0; i != n; ++i) {
    if (!flags[i] && std::isfinite(data[i].real()) && std::isfinite(data[i].imag())) {
      _data[i] += data[i] * weights[i];
      _weights[i] += weights[i];
      weightSum += weights[i];
    }
  }
  // This division (and in the next function) seems not strictly required and
  // could be removed, because all rows will have the same n, and it just scales
  // both weightSum and _summedWeight down by n, and they're divided by each
  // other later on, so it cancels out. TODO verify, fix and test this.
  weightSum /= n;
  _uvw[0] += uvw[0] * weightSum;
  _uvw[1] += uvw[1] * weightSum;
  _uvw[2] += uvw[2] * weightSum;
  _timeSum += time * weightSum;
  _unweightedTime = time;
  _summedWeight += weightSum;
  ++_averagedDataCount;
}

void AveragingMSRowProvider::AveragingBuffer::AddDataAndModel(
    size_t n, const std::complex<float>* data, const std::complex<float>* modelData,
    const bool* flags, const float* weights, const double* uvw, double time) {
  double weightSum = 0.0;
  for (size_t i = 0; i != n; ++i) {
    if (!flags[i] && std::isfinite(data[i].real()) && std::isfinite(data[i].imag()) &&
        std::isfinite(modelData[i].real()) && std::isfinite(modelData[i].imag())) {
      _data[i] += data[i] * weights[i];
      _modelData[i] += modelData[i] * weights[i];
      _weights[i] += weights[i];
      weightSum += weights[i];
    }
  }
  weightSum /= n;
  _uvw[0] += uvw[0] * weightSum;
  _uvw[1] += uvw[1] * weightSum;
  _uvw[2] += uvw[2] * weightSum;
  _timeSum += time * weightSum;
  _unweightedTime = time;
  _summedWeight += weightSum;
  ++_averagedDataCount;
}

void AveragingMSRowProvider::AveragingBuffer::Get(size_t n, std::complex<float>* data, bool* flags,
                                                  float* weights, double* uvw, double& time) {
  for (size_t i = 0; i != n; ++i) {
    flags[i] = (_weights[i] == 0.0);
    data[i] = flags[i] ? 0.0 : _data[i] / _weights[i];
    weights[i] = _weights[i];
  }
  if (_summedWeight == 0.0) {
    for (size_t i = 0; i != 3; ++i) uvw[i] = 0.0;
    time = _unweightedTime;
  } else {
    for (size_t i = 0; i != 3; ++i) uvw[i] = _uvw[i] / _summedWeight;
    time = _timeSum / _summedWeight;
  }
}

void AveragingMSRowProvider::AveragingBuffer::Get(size_t size, std::complex<float>* data,
                                                  std::complex<float>* modelData, bool* flags,
                                                  float* weights, double* uvw, double& time) {
  for (size_t i = 0; i != size; ++i) {
    flags[i] = (_weights[i] == 0.0);
    data[i] = flags[i] ? 0.0 : _data[i] / _weights[i];
    modelData[i] = flags[i] ? 0.0 : _modelData[i] / _weights[i];
    weights[i] = _weights[i];
  }
  if (_summedWeight == 0.0) {
    for (size_t i = 0; i != 3; ++i) uvw[i] = 0.0;
    time = _unweightedTime;
  } else {
    for (size_t i = 0; i != 3; ++i) uvw[i] = _uvw[i] / _summedWeight;
    time = _timeSum / _summedWeight;
  }
}

void AveragingMSRowProvider::AveragingBuffer::Reset(size_t n) {
  _data.assign(n, 0.0);
  _weights.assign(n, 0.0);
  if (!_modelData.empty()) _modelData.assign(n, 0.0);
  _uvw[0] = 0.0;
  _uvw[1] = 0.0;
  _uvw[2] = 0.0;
  _timeSum = 0.0;
  _unweightedTime = 0.0;
  _averagedDataCount = 0;
  _summedWeight = 0.0;
}

}  // namespace wsclean
