#ifndef SCHEDULING_JOB_PLACEMENT_H_
#define SCHEDULING_JOB_PLACEMENT_H_

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

#include "../main/settings.h"

namespace wsclean {

struct NodeChannels;

// The MPI node that a DistributableJob runs on. It can only be made from the channel-to-node map,
// so that all work for an output channel runs on the same node. Settings validates the map, so a
// job is never placed on a node that may not do work. Without MPI, all channels are placed on the
// main node (0).
class JobPlacement {
 public:
  // The placement of the work for an output channel.
  static JobPlacement OfChannel(const Settings& settings, size_t output_channel) {
    return JobPlacement(settings.UseMpi() ? settings.channel_to_node[output_channel] : 0);
  }

  // The nodes that handle output channels, each with its channels in increasing order.
  static std::vector<NodeChannels> PerNode(const Settings& settings);

  size_t Node() const { return node_; }

 private:
  explicit JobPlacement(size_t node) : node_(node) {}

  size_t node_;
};

// A node and the output channels that it handles.
struct NodeChannels {
  JobPlacement placement;
  std::vector<size_t> channels;
};

inline std::vector<NodeChannels> JobPlacement::PerNode(const Settings& settings) {
  std::vector<std::vector<size_t>> channels_per_node(std::max<size_t>(settings.n_mpi_nodes, 1));
  for (size_t channel = 0; channel != settings.channels_out; ++channel) {
    channels_per_node[OfChannel(settings, channel).Node()].push_back(channel);
  }
  std::vector<NodeChannels> result;
  for (size_t node = 0; node != channels_per_node.size(); ++node) {
    if (!channels_per_node[node].empty()) {
      result.push_back({JobPlacement(node), std::move(channels_per_node[node])});
    }
  }
  return result;
}

}  // namespace wsclean

#endif
