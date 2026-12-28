#ifndef DISTRIBUTED_NODE_SETTINGS_H_
#define DISTRIBUTED_NODE_SETTINGS_H_

#include <cstddef>

#include "../main/settings.h"

namespace wsclean {

/**
 * Prepares the settings for running with multiple nodes. All nodes must do this identically.
 * @param n_nodes The number of nodes, including the main node.
 */
inline void SetNodeSettings(Settings& settings, size_t n_nodes) {
  settings.n_mpi_nodes = n_nodes;

  if (settings.channel_to_node.empty()) {
    // Create a default channel-to-node mapping.
    settings.channel_to_node.reserve(settings.channels_out);
    if (!settings.master_does_work) --n_nodes;
    for (size_t channelIndex = 0; channelIndex < settings.channels_out; ++channelIndex) {
      // Use a round-robin distribution, since later channels have higher
      // frequencies and gridding is therefore more expensive.
      size_t node_index = channelIndex % n_nodes;
      if (!settings.master_does_work) ++node_index;
      settings.channel_to_node.push_back(node_index);
    }
  }
}

}  // namespace wsclean

#endif
