#ifndef MAIN_JOBS_REORDER_PIECE_JOB_H_
#define MAIN_JOBS_REORDER_PIECE_JOB_H_

#include <cstddef>
#include <filesystem>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

#include <aocommon/vectormap.h>

#include <schaapcommon/reordering/channelrange.h>
#include <schaapcommon/reordering/msselection.h>

#include "../../scheduling/job.h"

namespace wsclean {

class ImagingTable;
class MsHelper;
class Settings;

// Empty result. ReorderPieceJob has nothing to return.
class ReorderPieceJobResult final : public JobResult {
 public:
  void Serialize(aocommon::SerialOStream& stream) const override {}
  void Unserialize(aocommon::SerialIStream& stream) override {}
};

/**
 * Reorders one measurement set for the output channels of one node, on that node, with
 * -distributed-reorder. There is a job for each measurement set and node, see Make(). Each node
 * writes the reordered parts of its own channels, which only it grids and predicts, e.g. into
 * -node-local-temp-dir. The job holds copies of everything it needs, so that it can run on any
 * node.
 */
class ReorderPieceJob final : public DistributableJob {
 public:
  using Result = ReorderPieceJobResult;

  ReorderPieceJob() = default;
  ReorderPieceJob(JobDistribution distribution, size_t ms_index,
                  std::vector<size_t> output_channels,
                  std::vector<aocommon::VectorMap<schaapcommon::reordering::ChannelRange>> channels,
                  schaapcommon::reordering::MSSelection selection, bool is_predict_mode,
                  size_t piece_index)
      : DistributableJob(distribution),
        ms_index_(ms_index),
        piece_index_(piece_index),
        output_channels_(std::move(output_channels)),
        channels_(std::move(channels)),
        selection_(std::move(selection)),
        is_predict_mode_(is_predict_mode) {}

  // Makes a job for each measurement set and each node that handles output channels.
  static std::vector<ReorderPieceJob> Make(const Settings& settings, const MsHelper& ms_helper,
                                           const ImagingTable& imaging_table, bool is_predict_mode);

  std::unique_ptr<JobResult> Run(JobContext& context) override;

  std::string Description() const override { return "reorder piece"; }

  void Serialize(aocommon::SerialOStream& stream) const override;
  void Unserialize(aocommon::SerialIStream& stream) override;

  size_t MsIndex() const { return ms_index_; }
  size_t PieceIndex() const { return piece_index_; }
  const std::vector<size_t>& OutputChannels() const { return output_channels_; }
  const std::vector<aocommon::VectorMap<schaapcommon::reordering::ChannelRange>>& Channels() const {
    return channels_;
  }
  const schaapcommon::reordering::MSSelection& Selection() const { return selection_; }

  // Written into every piece directory: the serialized job, so that kept files
  // describe themselves.
  static constexpr std::string_view kDescriptorFilename = "wsclean-piece-descriptor";

  // The root directory for the piece part files: -node-local-temp-dir if set, otherwise
  // the directory of the other temporary files.
  static std::filesystem::path RootDirectory(const Settings& settings);
  // The directory for the part files of one piece.
  static std::filesystem::path PieceDirectory(const Settings& settings, size_t ms_index,
                                              size_t piece_index);

 private:
  size_t ms_index_ = 0;
  size_t piece_index_ = 0;
  std::vector<size_t> output_channels_;
  std::vector<aocommon::VectorMap<schaapcommon::reordering::ChannelRange>> channels_;
  schaapcommon::reordering::MSSelection selection_;
  bool is_predict_mode_ = false;
};

}  // namespace wsclean

#endif
