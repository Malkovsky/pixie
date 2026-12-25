#pragma once

#include <array>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

#include "pixie/decision_tree/detail/validate.h"

namespace pixie::decision_tree::detail {

// State s>0 leaves exactly s connected splits open for the parent tile.
// State 0 closes that tile and charges its root. Each child either cuts the
// edge (0) or contributes its own open component. These choices exhaust all
// connected partitions and the two remaining subproblems are independent.
template <unsigned K, class T>
auto partition_tiles(std::span<const NumericSplit<T>> splits) {
  // At most INT32_MAX charges of at most UINT32_MAX each.
  using Cost = std::pair<std::uint64_t, std::uint32_t>;
  struct State {
    std::array<Cost, K + 1> cost{};
    std::uint32_t leaves = 1;
  };
  // Entry 0 gives the optimal closed tile's size. Other entries give
  // the number of splits taken on the left (right = size - 1 - left).
  std::vector<std::array<std::uint8_t, K + 1>> choices(splits.size());
  std::vector<State> states(splits.size());
  const State leaf;
  std::vector<std::int32_t> order{0};
  order.reserve(splits.size());
  for (std::size_t i = 0; i < order.size(); ++i) {
    const auto& split = splits[order[i]];
    for (auto child : {split.left, split.right}) {
      if (child >= 0) {
        order.push_back(child);
      }
    }
  }
  for (auto it = order.rbegin(); it != order.rend(); ++it) {
    const auto node = *it;
    const auto& split = splits[node];
    const auto& left = split.left < 0 ? leaf : states[split.left];
    const auto& right = split.right < 0 ? leaf : states[split.right];
    auto& state = states[node];
    auto& choice = choices[node];
    state.leaves = left.leaves + right.leaves;
    for (unsigned s = 1; s <= K && s < state.leaves; ++s) {
      const unsigned first = s > right.leaves ? s - right.leaves : 0;
      for (unsigned l = first; l < s && l < left.leaves; ++l) {
        const auto a = left.cost[l];
        const auto b = right.cost[s - 1 - l];
        const Cost cost{a.first + b.first, a.second + b.second};
        if (l == first || cost < state.cost[s]) {
          state.cost[s] = cost;
          choice[s] = l;
        }
      }
      if (s == 1 || state.cost[s] <= state.cost[0]) {
        state.cost[0] = state.cost[s];
        choice[0] = s;
      }
    }
    // Minimize visits under uniform leaf weights, then the tile count.
    state.cost[0].first += state.leaves;
    ++state.cost[0].second;
  }
  return std::pair{std::move(choices), states[0].cost[0].second};
}

}  // namespace pixie::decision_tree::detail
