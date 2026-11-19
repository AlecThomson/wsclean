#ifndef AVERAGING_MS_ROW_PROVIDER_H
#define AVERAGING_MS_ROW_PROVIDER_H

#include "msrowprovider.h"

#include <stdexcept>

#include <aocommon/optionalnumber.h>
#include <aocommon/uvector.h>
#include <aocommon/vectorset.h>

namespace wsclean {

/**
 * This row provider averages the data in time with BDA: so input is regular data,
 * output is BDA data.
 *
 * Note that this differs from the BdaMsRowProvider, that takes BDA data as input
 * and outputs that.
 */
class AveragingMSRowProvider final : public MSRowProvider {
 public:
  AveragingMSRowProvider(double nWavelengthsAveraging, const std::string& msPath,
                         const schaapcommon::reordering::MSSelection& selection,
                         const aocommon::VectorSet<size_t>& selectedDataDescIds, size_t fieldId,
                         const std::string& dataColumnName, const std::string& modelColumnName,
                         bool requireModel);

  bool AtEnd() const override { return _flushPosition >= _nElements; }

  void NextRow() override;

  void ReadData(DataArray& data, FlagArray& flags, WeightArray& weights, double& u, double& v,
                double& w, uint32_t& dataDescId, uint32_t& antenna1, uint32_t& antenna2,
                uint32_t& fieldId, double& time, float& interval) override;

  void ReadModel(DataArray& model) override;

  void OutputStatistics() const override;

  WriteInfo GetWriteInfo() override {
    throw std::runtime_error(
        "Can't extrapolate baseline-dependent averaged data back to MS resolution");
  }

 private:
  class AveragingBuffer {
   public:
    AveragingBuffer()
        : _data(),
          _modelData(),
          _weights(),
          _uvw{0.0, 0.0, 0.0},
          _timeSum(0.0),
          _unweightedTime(0.0),
          _averagedDataCount(0),
          _summedWeight(0) {}

    bool IsInitialized() const { return !_data.empty(); }

    void Initialize(size_t bufferSize, bool includeModel);

    void AddData(size_t n, const std::complex<float>* data, const bool* flags, const float* weights,
                 const double* uvw, double time);

    void AddDataAndModel(size_t n, const std::complex<float>* data,
                         const std::complex<float>* modelData, const bool* flags,
                         const float* weights, const double* uvw, double time);

    size_t AveragedDataCount() const { return _averagedDataCount; }

    /**
     * Calculate the averaged data for this averaging buffer. This takes the aggregated sums
     * and divides them by the sum of applied weights.
     */
    void Get(size_t size, std::complex<float>* data, bool* flags, float* weights, double* uvw,
             double& time);

    /**
     * Similar to the other @ref Get() overload, but includes model data.
     */
    void Get(size_t size, std::complex<float>* data, std::complex<float>* modelData, bool* flags,
             float* weights, double* uvw, double& time);

    /**
     * Set this buffer to zero. This allows starting the aggregation of the next bin.
     */
    void Reset(size_t size);

    size_t Size() const { return _data.size(); }

   private:
    aocommon::UVector<std::complex<float>> _data;
    aocommon::UVector<std::complex<float>> _modelData;
    aocommon::UVector<float> _weights;
    double _uvw[3];
    double _timeSum;
    // In case all visibilities in an averaging buffer are flagged, it is still
    // desirable to at least return a time that is part of the observation:
    double _unweightedTime;
    size_t _averagedDataCount;
    double _summedWeight;
  };

  bool ProcessCurrentTimestep();

  /**
   * Returns true when the row that was just read from the MS starts after a
   * gap in time (i.e. it is more than kGapFactor integration times later than
   * the previously processed row). Averaging buffers must not be filled across
   * such a gap.
   */
  bool IsTimeGap() const {
    return previous_time_ && constant_interval_ > 0.0f &&
           (_currentTime - *previous_time_) > (kGapFactor * constant_interval_);
  }

  /**
   * Moves the content of the given averaging buffer into the "current" arrays,
   * so that it can be read with ReadData(). The buffer is not reset.
   */
  void EmitBuffer(size_t elementIndex);

  /**
   * Emits the next non-empty buffer at or after _gapFlushPosition and resets
   * it. Returns false when no more partially filled buffers are left.
   */
  bool FlushNextBufferAtGap();

  typedef std::tuple<double, double, double> Pos;

  aocommon::UVector<size_t> _averagingFactors;
  std::vector<AveragingBuffer> _buffers;
  aocommon::VectorMap<size_t> _spwIndexToDataDescId;
  aocommon::VectorMap<size_t> _dataDescIdToSpwIndex;

  size_t _nAntennae;

  DataArray _currentData, _currentModel;
  FlagArray _currentFlags;
  WeightArray _currentWeights;
  size_t _averagedDataDescId;
  size_t _averagedAntenna1Index;
  size_t _averagedAntenna2Index;
  float averaged_interval_ = 0.0;
  size_t _nElements;

  // Once the Measurement Set has completely been read, the buffer might be
  // still full. This value represents the position within that buffer at that
  // point
  size_t _flushPosition;

  // A new row is considered to come after a gap when its TIME is more than
  // kGapFactor x INTERVAL later than the previous row. Bins are never averaged
  // across such a gap: partially filled bins are emitted as-is first.
  static constexpr double kGapFactor = 1.5;

  // TIME of the row that was processed last. Used to detect gaps in time.
  aocommon::OptionalNumber<double> previous_time_;

  // State for flushing partially filled buffers when a gap is encountered.
  // The row that follows the gap has already been read from the MS (so
  // MSRowProvider is positioned on it), but is only added to the buffers after
  // the flush has been completed. Because emitting a buffer overwrites
  // _currentTime and _currentUVWArray, these are stored here meanwhile.
  bool gap_flush_active_ = false;
  size_t gap_flush_position_ = 0;
  double deferred_time_ = 0.0;
  double deferred_uvw_[3] = {0.0, 0.0, 0.0};

  // Some statistics
  size_t _averagedRowCount;
  size_t _averageFactorSum;
  size_t _rowCount;
  size_t _fieldId;
  float constant_interval_ = 0.0;
};

}  // namespace wsclean

#endif
