#pragma once

#include <algorithm>
#include <optional>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "pixie/decision_tree/bottom_up.h"
#include "pixie/decision_tree/cohort.h"
#include "pixie/decision_tree/path_mask.h"

namespace pixie::decision_tree {

/// Explicit strategies build only the requested representation.
enum class Strategy { Auto, Path, BottomUp, Cohort7, Cohort15 };

/// Owning, single-output mixed forest. Auto prefers path masks for short
/// batches and bottom-up SIMD for large batches of eligible small trees.
/// Larger trees use connected tiles and regroup rows at each exit.
template <class T>
class InferenceEngine {
  static_assert(std::is_same_v<T, float> || std::is_same_v<T, double>);
  std::optional<PathMaskForest> path_;
  std::optional<BottomUpForest<T>> bottom_;
  std::optional<CohortForest<T, 7>> seven_;
  std::optional<CohortForest<T, 15>> fifteen_;
  std::size_t width_ = 0;

 public:
  /// Copies the model. Values use original leaf IDs. Optional row-major
  /// profile rows affect only cohort partitioning. Malformed input throws
  /// invalid_argument; exceeding an explicit strategy's limits throws
  /// length_error.
  InferenceEngine(const std::vector<std::vector<MixedSplit<T>>>& trees,
                  const std::vector<std::vector<double>>& values,
                  Strategy strategy = Strategy::Auto,
                  std::span<const T> profile = {},
                  std::size_t profile_width = 0) {
    std::size_t largest = 0;
    for (const auto& tree : trees) {
      largest = std::max(largest, tree.size());
      for (const auto& node : tree) {
        width_ = std::max(width_, std::size_t(node.split.feature) + 1);
      }
    }
    if (!profile.empty() && (!profile_width || profile_width < width_ ||
                             profile.size() % profile_width)) {
      throw std::invalid_argument("Invalid profile dimensions");
    }
    if (strategy == Strategy::Auto && largest < 32) {
      try {
        bottom_.emplace(trees, values);
      } catch (const std::length_error&) {
        // Wide domains use the hierarchical representation instead.
      }
      if (bottom_) {
        if constexpr (std::is_same_v<T, double>) {
          try {
            path_.emplace(trees, values);
          } catch (const std::length_error&) {
            // Bottom-up also supports single rows.
          }
        }
        return;
      }
    }
    if (strategy == Strategy::Auto) {
      strategy = largest < 512 ? Strategy::Cohort7 : Strategy::Cohort15;
    }
    switch (strategy) {
      case Strategy::Path:
        if constexpr (std::is_same_v<T, double>) {
          path_.emplace(trees, values);
        } else {
          std::vector<std::vector<MixedSplit<double>>> wide(trees.size());
          for (std::size_t i = 0; i < trees.size(); ++i) {
            for (const auto& [s, ids] : trees[i]) {
              wide[i].push_back({{s.feature, s.threshold, s.left, s.right,
                                  s.strict, s.nan_right},
                                 ids});
            }
          }
          path_.emplace(wide, values);
        }
        break;
      case Strategy::BottomUp:
        bottom_.emplace(trees, values);
        break;
      case Strategy::Cohort7:
        seven_.emplace(trees, values, profile, profile_width);
        break;
      case Strategy::Cohort15:
        fifteen_.emplace(trees, values, profile, profile_width);
        break;
      default:
        throw std::invalid_argument("Unknown strategy");
    }
  }

  /// Owned buffer capacities in bytes, excluding this object and call scratch.
  [[nodiscard]] std::size_t size_bytes() const noexcept {
    return (path_ ? path_->size_bytes() : 0) +
           (bottom_ ? bottom_->size_bytes() : 0) +
           (seven_ ? seven_->size_bytes() : 0) +
           (fifteen_ ? fifteen_->size_bytes() : 0);
  }

  /// Overwrites out with raw sums in tree order. Nonoverlapping spans are
  /// borrowed for the call. Throws invalid_argument for incorrect dimensions.
  void evaluate(std::span<const T> rows,
                std::size_t count,
                std::size_t width,
                std::span<double> out) const {
    if (width < width_ || count != out.size() ||
        (count && rows.size() / count != width) ||
        rows.size() != count * width) {
      throw std::invalid_argument("Invalid inference dimensions");
    }
    if (!count) {
      return;
    }
    if (seven_) {
      return seven_->evaluate(rows, count, width, out);
    }
    if (fifteen_) {
      return fifteen_->evaluate(rows, count, width, out);
    }
    bool use_batch = !path_;
#if defined(__AVX512BW__)
    use_batch |= count >= 64;
#elif defined(__AVX2__)
    use_batch |= count >= 256;
#endif
    if (bottom_ && use_batch) {
      return bottom_->evaluate(rows, count, width, out);
    }
    std::vector<double> widened;
    if constexpr (std::is_same_v<T, float>) {
      widened.resize(width_);
    }
    for (auto& sum : out) {
      if constexpr (std::is_same_v<T, float>) {
        std::copy_n(rows.begin(), width_, widened.begin());
        sum = path_->evaluate(widened);
      } else {
        sum = path_->evaluate(rows.first(width));
      }
      rows = rows.subspan(width);
    }
  }
};
}  // namespace pixie::decision_tree
