#ifndef SCHEDULING_JOB_DISTRIBUTION_H_
#define SCHEDULING_JOB_DISTRIBUTION_H_

#include <cassert>
#include <cstddef>
#include <vector>

#include "../main/settings.h"

#include "jobplacement.h"

namespace wsclean {

/**
 * How a DistributableJob is distributed over the MPI nodes. It is one of a
 * fixed set of rules, which whoever makes the job chooses, so that job types
 * don't decide where they run. The scheduler resolves the rule to a node when
 * it runs the job. Without MPI, all jobs run on the main node.
 */
class JobDistribution {
 public:
  // On the main node, e.g. to split work into jobs without distributing it.
  static JobDistribution OnMainNode() { return JobDistribution(Kind::kMainNode, 0); }

  // On the node of an output channel in the channel-to-node map, so that all
  // work for an output channel runs on the same node.
  static JobDistribution ByChannel(size_t output_channel) {
    return JobDistribution(Kind::kChannel, output_channel);
  }

  // On one of the nodes that do work, see JobPlacement::PerNode(): the index
  // modulo their number, to balance a set of jobs over the nodes. Whoever
  // makes the jobs chooses their indices, e.g. round robin or by cost.
  static JobDistribution Balanced(size_t index) { return JobDistribution(Kind::kBalanced, index); }

  // The node that the job runs on.
  size_t Node(const Settings& settings) const {
    switch (kind_) {
      case Kind::kMainNode:
        break;
      case Kind::kChannel:
        return JobPlacement::OfChannel(settings, value_).Node();
      case Kind::kBalanced: {
        const std::vector<NodeChannels> nodes = JobPlacement::PerNode(settings);
        // Settings validation requires at least one output channel.
        assert(!nodes.empty());
        return nodes[value_ % nodes.size()].placement.Node();
      }
    }
    return 0;
  }

 private:
  enum class Kind { kMainNode, kChannel, kBalanced };

  JobDistribution(Kind kind, size_t value) : kind_(kind), value_(value) {}

  Kind kind_;
  size_t value_;
};

}  // namespace wsclean

#endif
