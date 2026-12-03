#ifndef MS_DATA_DESCRIPTION_H
#define MS_DATA_DESCRIPTION_H

#include "msprovider.h"
#include "reorderedmsprovider.h"

#include <aocommon/io/serialstreamfwd.h>
#include <aocommon/vectormap.h>

#include "../structures/inmemoryreordering.h"

#include <schaapcommon/reordering/channelrange.h>
#include <schaapcommon/reordering/storagemanagertype.h>

#include <memory>

namespace wsclean {

class InMemoryHandle;

/**
 * This class contains all the information necessary to open
 * a dataset. In particular, it provides all the information
 * to create an MSProvider object.
 *
 * For distributed computations, an object of this class can
 * be transferred to another node, and thereby provide all the
 * information to that node for reading the data.
 */
class MSDataDescription {
 public:
  static std::unique_ptr<MSDataDescription> ForContiguous(
      const std::string& filename, const std::string& dataColumnName,
      const std::string& modelColumnName, bool sortMsInTime,
      schaapcommon::reordering::StorageManagerType modelStorageManager,
      const schaapcommon::reordering::MSSelection& selection,
      const aocommon::VectorMap<schaapcommon::reordering::ChannelRange>& channel_selection,
      aocommon::PolarizationEnum polarization, bool useMPI) {
    std::unique_ptr<MSDataDescription> mdd(new MSDataDescription());
    mdd->_isReordered = false;
    mdd->_useMPI = useMPI;
    mdd->_sortMsInTime = sortMsInTime;
    mdd->_polarization = polarization;
    mdd->_selection = selection;
    mdd->_channel_selection = channel_selection;
    mdd->_filename = filename;
    mdd->_dataColumnName = dataColumnName;
    mdd->_modelColumnName = modelColumnName;
    mdd->_modelStorageManager = modelStorageManager;
    return mdd;
  }

  static std::unique_ptr<MSDataDescription> ForReordered(ReorderedHandle reorderedHandle,
                                                         size_t partIndex,
                                                         aocommon::PolarizationEnum polarization,
                                                         bool useMPI) {
    std::unique_ptr<MSDataDescription> mdd(new MSDataDescription());
    mdd->_isReordered = true;
    mdd->_useMPI = useMPI;
    mdd->_polarization = polarization;
    mdd->_reorderedHandle = std::move(reorderedHandle);
    mdd->_partIndex = partIndex;
    return mdd;
  }

  // The description names the measurement set and output channel; the node that
  // executes the job resolves them against the pieces it wrote itself, see
  // ReorderPieceJob.
  static std::unique_ptr<MSDataDescription> ForDistributedReordered(
      size_t ms_index, size_t output_channel_index, aocommon::PolarizationEnum polarization,
      bool useMPI) {
    std::unique_ptr<MSDataDescription> mdd(new MSDataDescription());
    mdd->_isDistributedReordered = true;
    mdd->_useMPI = useMPI;
    mdd->_polarization = polarization;
    mdd->_msIndex = ms_index;
    mdd->_outputChannelIndex = output_channel_index;
    return mdd;
  }

  static std::unique_ptr<MSDataDescription> ForInMemory(InMemoryHandle& in_memory_handle,
                                                        const std::string& filename_or_empty,
                                                        size_t partIndex,
                                                        aocommon::PolarizationEnum polarization,
                                                        bool useMPI) {
    std::unique_ptr<MSDataDescription> mdd(new MSDataDescription());
    mdd->_isReordered = false;
    mdd->_isInMemory = true;
    mdd->_useMPI = useMPI;
    mdd->_polarization = polarization;
    mdd->_inMemoryHandle = &in_memory_handle;
    mdd->_partIndex = partIndex;
    mdd->_filename = filename_or_empty;
    return mdd;
  }

  // True if the description names the measurement set and output channel of a piece
  // that has to be resolved on the executing node, see ForDistributedReordered().
  bool IsDistributedReordered() const { return _isDistributedReordered; }
  size_t MsIndex() const { return _msIndex; }
  size_t OutputChannelIndex() const { return _outputChannelIndex; }
  aocommon::PolarizationEnum Polarization() const { return _polarization; }
  std::unique_ptr<MSProvider> GetProvider() const;

  // True if the data is read from reordered files, which hold the data of one output channel.
  bool IsReordered() const { return _isReordered; }

  /**
   * A MSSelection object that identifies the data range of the
   * measurement set that is selected.
   */
  const schaapcommon::reordering::MSSelection& Selection() const { return _selection; }

  void Serialize(aocommon::SerialOStream& stream) const;
  static std::unique_ptr<MSDataDescription> Unserialize(aocommon::SerialIStream& stream);

 private:
  MSDataDescription() = default;

  // Common
  bool _isReordered = false;
  bool _isInMemory = false;
  bool _useMPI = false;
  bool _sortMsInTime = false;
  aocommon::PolarizationEnum _polarization;
  std::string _filename;

  // Contiguous
  std::string _dataColumnName;
  std::string _modelColumnName;
  schaapcommon::reordering::StorageManagerType _modelStorageManager;
  schaapcommon::reordering::MSSelection _selection;
  aocommon::VectorMap<schaapcommon::reordering::ChannelRange> _channel_selection;

  // Reordered
  ReorderedHandle _reorderedHandle;
  size_t _partIndex;
  // Distributed reordered
  bool _isDistributedReordered = false;
  size_t _msIndex = 0;
  size_t _outputChannelIndex = 0;

  // In memory
  InMemoryHandle* _inMemoryHandle;
};

}  // namespace wsclean

#endif
