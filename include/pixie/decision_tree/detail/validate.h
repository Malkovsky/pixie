#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include "pixie/decision_tree.h"

namespace pixie::decision_tree::detail {

// Both builders require a tree, not a DAG. Check reachability iteratively
// before any narrowing or writes to the caller's permutation.
template <class Feature, class T>
std::size_t Validate(std::span<const NumericSplit<T>> splits,
                     std::span<std::uint32_t> ids) {
  const auto n = splits.size();
  if (n > std::numeric_limits<std::int32_t>::max() ||
      (!ids.empty() && ids.size() != n + 1)) {
    throw std::invalid_argument("Invalid split count or leaf map size");
  }
  if (!n) {
    return 0;
  }
  std::vector<bool> visited(n), leaves(n + 1);
  std::vector<std::int32_t> pending{0};
  std::size_t width = 0;
  std::size_t count = 0;
  while (!pending.empty()) {
    const auto i = pending.back();
    pending.pop_back();
    if (i < 0) {
      const auto id = static_cast<std::size_t>(~i);
      if (id > n || leaves[id]) {
        throw std::invalid_argument("Invalid leaf");
      }
      leaves[id] = true;
      continue;
    }
    if (static_cast<std::size_t>(i) >= n || visited[i]) {
      throw std::invalid_argument("Invalid or repeated split");
    }
    visited[i] = true;
    ++count;
    const auto& s = splits[i];
    if (s.feature > std::numeric_limits<Feature>::max() ||
        s.feature == std::numeric_limits<std::size_t>::max() ||
        std::isnan(s.threshold)) {
      throw std::invalid_argument("Invalid feature index or NaN threshold");
    }
    width = std::max(width, std::size_t{s.feature} + 1);
    pending.push_back(s.right);
    pending.push_back(s.left);
  }
  if (count != n) {
    throw std::invalid_argument("Unreachable split");
  }
  return width;
}

}  // namespace pixie::decision_tree::detail
