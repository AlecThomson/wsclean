#include "reorderpiecejob.h"

#include <cstdint>
#include <fstream>
#include <optional>
#include <stdexcept>

#include <aocommon/io/serialistream.h>
#include <aocommon/io/serialostream.h>

#include "../mshelper.h"
#include "../settings.h"

#include "../../msproviders/reordering/reorderms.h"
#include "../../scheduling/jobplacement.h"
#include "../../scheduling/jobscheduler.h"

namespace wsclean {

namespace {

constexpr uint32_t kDescriptorVersion = 1;

void SerializePieceChannels(
    aocommon::SerialOStream& stream,
    const std::vector<aocommon::VectorMap<schaapcommon::reordering::ChannelRange>>& channels) {
  stream.UInt64(channels.size());
  for (const aocommon::VectorMap<schaapcommon::reordering::ChannelRange>& channel_map : channels) {
    stream.UInt64(channel_map.Size());
    for (const schaapcommon::reordering::ChannelRange& range : channel_map) {
      stream.UInt64(range.data_desc_id).UInt64(range.start).UInt64(range.end);
    }
  }
}

void UnserializePieceChannels(
    aocommon::SerialIStream& stream,
    std::vector<aocommon::VectorMap<schaapcommon::reordering::ChannelRange>>& channels) {
  channels.resize(stream.UInt64());
  for (aocommon::VectorMap<schaapcommon::reordering::ChannelRange>& channel_map : channels) {
    channel_map.Resize(stream.UInt64());
    for (schaapcommon::reordering::ChannelRange& range : channel_map) {
      stream.UInt64(range.data_desc_id).UInt64(range.start).UInt64(range.end);
    }
  }
}

// The channel ranges of one output channel in one measurement set: nullopt if
// the output channel has no data in the measurement set.
std::optional<aocommon::VectorMap<schaapcommon::reordering::ChannelRange>>
GenerateSingleChannelInfo(const MsHelper& ms_helper, const ImagingTable& imaging_table,
                          size_t output_channel, size_t ms_index) {
  for (const ImagingTableEntry& entry : imaging_table) {
    if (entry.outputChannelIndex == output_channel) {
      aocommon::VectorMap<schaapcommon::reordering::ChannelRange> range =
          ms_helper.GenerateChannelPartInfo(entry, ms_index);
      if (!range.Empty()) return std::move(range);
    }
  }
  return std::nullopt;
}

// The output channels of one reorder piece in one measurement set, with their
// channel ranges. Channels without data are left out, so the two vectors stay aligned.
struct PieceChannels {
  std::vector<size_t> output_channels;
  std::vector<aocommon::VectorMap<schaapcommon::reordering::ChannelRange>> channels;
};

PieceChannels GeneratePieceChannelData(const MsHelper& ms_helper, const ImagingTable& imaging_table,
                                       const std::vector<size_t>& node_channels, size_t ms_index) {
  PieceChannels result;
  for (size_t output_channel : node_channels) {
    std::optional<aocommon::VectorMap<schaapcommon::reordering::ChannelRange>> single =
        GenerateSingleChannelInfo(ms_helper, imaging_table, output_channel, ms_index);
    if (!single) continue;
    result.output_channels.push_back(output_channel);
    result.channels.push_back(std::move(*single));
  }
  return result;
}

}  // namespace

std::vector<ReorderPieceJob> ReorderPieceJob::Make(const Settings& settings,
                                                   const MsHelper& ms_helper,
                                                   const ImagingTable& imaging_table,
                                                   bool is_predict_mode) {
  std::vector<ReorderPieceJob> jobs;
  for (size_t ms_index = 0; ms_index != settings.filenames.size(); ++ms_index) {
    size_t piece_index = 0;
    for (const NodeChannels& node : JobPlacement::PerNode(settings)) {
      PieceChannels piece_channels =
          GeneratePieceChannelData(ms_helper, imaging_table, node.channels, ms_index);
      if (piece_channels.channels.empty()) continue;
      // On the node of its channels, which only that node grids and predicts.
      jobs.emplace_back(JobDistribution::ByChannel(piece_channels.output_channels.front()),
                        ms_index, std::move(piece_channels.output_channels),
                        std::move(piece_channels.channels), ms_helper.GlobalSelection(),
                        is_predict_mode, piece_index);
      ++piece_index;
    }
  }
  return jobs;
}

std::unique_ptr<JobResult> ReorderPieceJob::Run(JobContext& context) {
  const Settings& settings = context.settings;
  const std::filesystem::path directory = PieceDirectory(settings, ms_index_, piece_index_);
  std::filesystem::create_directories(directory);
  // The handle is kept by the scheduler of this node, which removes the part files
  // again when it is destroyed.
  ReorderedHandle handle =
      ReorderMS(settings.filenames[ms_index_], channels_, selection_, settings.dataColumnName,
                settings.modelColumnName, settings.modelStorageManager, is_predict_mode_, settings,
                directory.string());
  context.scheduler.RegisterReorderedHandle(ms_index_, output_channels_, std::move(handle),
                                            directory, settings.saveReorder);

  // Write the serialized job as the descriptor of the piece directory, so that kept
  // files can be interpreted without the settings that produced them.
  aocommon::SerialOStream descriptor_stream;
  descriptor_stream.UInt32(kDescriptorVersion).Object(*this);
  const std::filesystem::path descriptor_path = directory / kDescriptorFilename;
  std::ofstream descriptor_file(descriptor_path, std::ios::binary);
  if (!descriptor_file)
    throw std::runtime_error("Error opening reorder piece descriptor '" + descriptor_path.string() +
                             "'");
  descriptor_file.write(reinterpret_cast<const char*>(descriptor_stream.data()),
                        descriptor_stream.size());
  if (!descriptor_file)
    throw std::runtime_error("Error writing reorder piece descriptor '" + descriptor_path.string() +
                             "'");

  return std::make_unique<ReorderPieceJobResult>();
}

std::filesystem::path ReorderPieceJob::RootDirectory(const Settings& settings) {
  if (!settings.node_local_temporary_directory.empty()) {
    return std::filesystem::path(settings.node_local_temporary_directory);
  }
  if (!settings.temporaryDirectory.empty()) {
    return std::filesystem::path(settings.temporaryDirectory);
  }
  return std::filesystem::path(settings.filenames.front()).parent_path();
}

std::filesystem::path ReorderPieceJob::PieceDirectory(const Settings& settings, size_t ms_index,
                                                      size_t piece_index) {
  return RootDirectory(settings) / ("wsclean-reorder-piece-ms" + std::to_string(ms_index) + "-" +
                                    std::to_string(piece_index));
}

void ReorderPieceJob::Serialize(aocommon::SerialOStream& stream) const {
  stream.UInt64(ms_index_).UInt64(piece_index_).VectorUInt64(output_channels_);
  SerializePieceChannels(stream, channels_);
  stream.Object(selection_).Bool(is_predict_mode_);
}

void ReorderPieceJob::Unserialize(aocommon::SerialIStream& stream) {
  stream.UInt64(ms_index_).UInt64(piece_index_).VectorUInt64(output_channels_);
  UnserializePieceChannels(stream, channels_);
  stream.Object(selection_).Bool(is_predict_mode_);
}

}  // namespace wsclean
