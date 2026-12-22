#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include "pixie/decision_tree.h"

namespace pixie::decision_tree::detail {

// Builders use nonnegative split indices and complemented leaf IDs.
template <class T>
struct NumericSplit {
  std::uint32_t feature;
  T threshold;
  std::int32_t left;
  std::int32_t right;
  bool strict = false;
  bool nan_right = false;
  bool category_nan_left = false;
};

template <class T>
struct MixedSplit {
  NumericSplit<T> split;
  std::vector<std::uint32_t> categories;  // Empty for numerical splits.
};

// Require a tree, not a DAG. Walk iteratively to handle deep spines.
template <class T>
std::size_t Validate(std::span<const NumericSplit<T>> splits) {
  const auto n = splits.size();
  if (n > std::numeric_limits<std::int32_t>::max()) {
    throw std::invalid_argument("Invalid split count");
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
    if (s.feature == std::numeric_limits<std::size_t>::max() ||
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
