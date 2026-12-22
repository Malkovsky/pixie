#pragma once

#include <array>
#include <bit>
#include <type_traits>

#if defined(__AVX512F__) || defined(__AVX2__)
#include <immintrin.h>
#endif

#include "pixie/decision_tree/detail/validate.h"

namespace pixie::decision_tree {

/// Owns a forest and evaluates one dense row across independent trees.
template <class T>
class HorizontalForest {
  using Node = std::int32_t;
  static_assert(std::is_same_v<T, float> || std::is_same_v<T, double>);
#if defined(__AVX512F__)
  static constexpr unsigned lanes = 64 / sizeof(T);
#else
  static constexpr unsigned lanes = 32 / sizeof(T);
#endif
  using Block = std::array<Node, lanes>;

 public:
  /// Copies trees in input order. Throws invalid_argument for malformed trees,
  /// NaN thresholds, or more than INT32_MAX splits across the forest.
  explicit HorizontalForest(
      std::span<const std::vector<NumericSplit<T>>> trees) {
    roots_.reserve(trees.size());
    for (const auto& tree : trees) {
      if (tree.size() > std::numeric_limits<Node>::max() - splits_.size()) {
        throw std::invalid_argument("Too many forest splits");
      }
      width_ = std::max(width_, detail::Validate<std::uint32_t, T>(tree, {}));
      const auto base = static_cast<Node>(splits_.size());
      roots_.push_back(tree.empty() ? ~0 : base);
      for (auto s : tree) {
        if (s.left >= 0) {
          s.left += base;
        }
        if (s.right >= 0) {
          s.right += base;
        }
        splits_.push_back(s);
      }
    }
  }

  /// Owned buffer capacity in bytes, excluding the object and caller scratch.
  [[nodiscard]] std::size_t size_bytes() const noexcept {
    return roots_.capacity() * sizeof(Node) +
           splits_.capacity() * sizeof(NumericSplit<T>);
  }

  /// Reusable workspace for one concurrent compact call.
  class Scratch {
   public:
    /// Allocates space for up to trees input trees, including constants.
    explicit Scratch(std::size_t trees) : nodes_(trees), ids_(trees) {}

   private:
    friend class HorizontalForest;
    std::vector<Node> nodes_;
    std::vector<std::size_t> ids_;
  };

  /// Writes one original leaf ID per tree in input order (0 for constants).
  /// Finishes each fixed chunk serially at or below cutoff active lanes.
  /// Throws invalid_argument for a short row or an output of the wrong size.
  void chunks(std::span<const T> row,
              std::span<std::uint32_t> out,
              unsigned cutoff = 0) const {
    check(row, out);
    for (std::size_t i = 0; i < roots_.size(); i += lanes) {
      const auto n = std::min<std::size_t>(lanes, roots_.size() - i);
      Block nodes{};
      std::copy_n(roots_.data() + i, n, nodes.begin());
      unsigned active = 0;
      for (unsigned j = 0; j < n; ++j) {
        active |= unsigned(nodes[j] >= 0) << j;
      }
      while (static_cast<unsigned>(std::popcount(active)) > cutoff) {
        active = step(row, nodes, active);
      }
      for (unsigned j = 0; j < n; ++j) {
        out[i + j] = finish(row, nodes[j]);
      }
    }
  }

  /// Same results and span requirements as chunks. Packs survivors after each
  /// level and finishes serially at or below cutoff active trees forest-wide.
  /// Throws invalid_argument also if scratch cannot hold all input trees.
  void compact(std::span<const T> row,
               std::span<std::uint32_t> out,
               Scratch& scratch,
               unsigned cutoff = 0) const {
    check(row, out);
    auto& nodes = scratch.nodes_;
    auto& ids = scratch.ids_;
    if (nodes.size() < roots_.size() || ids.size() < roots_.size()) {
      throw std::invalid_argument("Short forest scratch");
    }
    std::size_t count = 0;
    for (std::size_t i = 0; i < roots_.size(); ++i) {
      if (roots_[i] < 0) {
        out[i] = 0;
      } else {
        nodes[count] = roots_[i];
        ids[count++] = i;
      }
    }
    while (count > cutoff) {
      std::size_t keep = 0;
      for (std::size_t i = 0; i < count; i += lanes) {
        const auto n = std::min<std::size_t>(lanes, count - i);
        Block block{};
        std::copy_n(nodes.data() + i, n, block.begin());
        step(row, block, (1u << n) - 1);
        // The write cursor never passes the current input lane.
        for (unsigned j = 0; j < n; ++j) {
          const auto id = ids[i + j];
          if (block[j] < 0) {
            out[id] = ~block[j];
          } else {
            nodes[keep] = block[j];
            ids[keep++] = id;
          }
        }
      }
      count = keep;
    }
    for (std::size_t i = 0; i < count; ++i) {
      out[ids[i]] = finish(row, nodes[i]);
    }
  }

 private:
  std::size_t width_ = 0;
  std::vector<Node> roots_;
  std::vector<NumericSplit<T>> splits_;

  void check(std::span<const T> row, std::span<std::uint32_t> out) const {
    if (row.size() < width_ || out.size() != roots_.size()) {
      throw std::invalid_argument("Invalid forest row or output size");
    }
  }

  std::uint32_t finish(std::span<const T> row, Node node) const {
    while (node >= 0) {
      const auto& s = splits_[node];
      const T x = row[s.feature];
      const bool right = std::isnan(x)
                             ? s.nan_right
                             : (s.strict ? x >= s.threshold : x > s.threshold);
      node = right ? s.right : s.left;
    }
    return ~node;
  }

  // Gather only live lanes. Completed lanes retain their encoded leaves.
  unsigned step(std::span<const T> row, Block& nodes, unsigned active) const {
    alignas(64) std::array<T, lanes> values{};
    alignas(64) std::array<T, lanes> thresholds{};
    unsigned strict = 0, nan_right = 0;
    for (unsigned mask = active; mask; mask &= mask - 1) {
      const auto j = std::countr_zero(mask);
      const auto& s = splits_[nodes[j]];
      values[j] = row[s.feature];
      thresholds[j] = s.threshold;
      strict |= unsigned(s.strict) << j;
      nan_right |= unsigned(s.nan_right) << j;
    }
    unsigned greater = 0, equal = 0, nan = 0;
#if defined(__AVX512F__)
    if constexpr (std::is_same_v<T, float>) {
      const auto x = _mm512_loadu_ps(values.data());
      const auto t = _mm512_loadu_ps(thresholds.data());
      greater = _mm512_cmp_ps_mask(x, t, _CMP_GT_OQ);
      equal = _mm512_cmp_ps_mask(x, t, _CMP_EQ_OQ);
      nan = _mm512_cmp_ps_mask(x, x, _CMP_UNORD_Q);
    } else {
      const auto x = _mm512_loadu_pd(values.data());
      const auto t = _mm512_loadu_pd(thresholds.data());
      greater = _mm512_cmp_pd_mask(x, t, _CMP_GT_OQ);
      equal = _mm512_cmp_pd_mask(x, t, _CMP_EQ_OQ);
      nan = _mm512_cmp_pd_mask(x, x, _CMP_UNORD_Q);
    }
#elif defined(__AVX2__)
    if constexpr (std::is_same_v<T, float>) {
      const auto x = _mm256_loadu_ps(values.data());
      const auto t = _mm256_loadu_ps(thresholds.data());
      greater = _mm256_movemask_ps(_mm256_cmp_ps(x, t, _CMP_GT_OQ));
      equal = _mm256_movemask_ps(_mm256_cmp_ps(x, t, _CMP_EQ_OQ));
      nan = _mm256_movemask_ps(_mm256_cmp_ps(x, x, _CMP_UNORD_Q));
    } else {
      const auto x = _mm256_loadu_pd(values.data());
      const auto t = _mm256_loadu_pd(thresholds.data());
      greater = _mm256_movemask_pd(_mm256_cmp_pd(x, t, _CMP_GT_OQ));
      equal = _mm256_movemask_pd(_mm256_cmp_pd(x, t, _CMP_EQ_OQ));
      nan = _mm256_movemask_pd(_mm256_cmp_pd(x, x, _CMP_UNORD_Q));
    }
#else
    for (unsigned j = 0; j < lanes; ++j) {
      greater |= unsigned(values[j] > thresholds[j]) << j;
      equal |= unsigned(values[j] == thresholds[j]) << j;
      nan |= unsigned(std::isnan(values[j])) << j;
    }
#endif
    const unsigned right = greater | (equal & strict) | (nan & nan_right);
    unsigned next = 0;
    for (; active; active &= active - 1) {
      const auto j = std::countr_zero(active);
      const auto& s = splits_[nodes[j]];
      nodes[j] = right & (1u << j) ? s.right : s.left;
      next |= unsigned(nodes[j] >= 0) << j;
    }
    return next;
  }
};

}  // namespace pixie::decision_tree
