#pragma once

#include <numeric>

#include "pixie/decision_tree/detail/validate.h"

namespace pixie::decision_tree {

/// Direct scalar traversal with input numbering and signed child pairs.
template <class T>
class ScalarTree : public DecisionTreeBase<ScalarTree<T>, T> {
 public:
  /// Copies splits. If nonempty, original_ids receives the identity
  /// permutation. Throws invalid_argument for malformed trees, NaN thresholds,
  /// more than INT32_MAX splits or a nonempty output of length other than n+1.
  explicit ScalarTree(std::span<const NumericSplit<T>> splits,
                      std::span<std::uint32_t> original_ids = {})
      : width_(detail::Validate<std::uint32_t>(splits, original_ids)),
        splits_(splits.begin(), splits.end()) {
    std::iota(original_ids.begin(), original_ids.end(), 0u);
  }

 private:
  friend class DecisionTreeBase<ScalarTree<T>, T>;
  std::size_t width_;
  std::vector<NumericSplit<T>> splits_;

  std::uint32_t evaluate_impl(std::span<const T> row) const {
    if (row.size() < width_) {
      throw std::invalid_argument("Short input row");
    }
    if (splits_.empty()) {
      return 0;
    }
    std::int32_t i = 0;
    do {
      const auto& s = splits_[i];
      const T x = row[s.feature];
      const bool right = std::isnan(x)
                             ? s.nan_right
                             : (s.strict ? x >= s.threshold : x > s.threshold);
      i = right ? s.right : s.left;
    } while (i >= 0);
    return ~i;
  }

  std::size_t leaf_count_impl() const noexcept { return splits_.size() + 1; }
  std::size_t size_bytes_impl() const noexcept {
    return splits_.capacity() * sizeof(NumericSplit<T>);
  }
};

}  // namespace pixie::decision_tree
