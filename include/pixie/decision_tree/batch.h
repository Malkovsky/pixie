#pragma once

#include <array>
#include <bit>
#include <type_traits>

#if defined(__AVX512F__) || defined(__AVX2__)
#include <immintrin.h>
#endif

#include "pixie/decision_tree/detail/validate.h"

namespace pixie::decision_tree {
namespace detail {

/// Bit i selects the right child for column[i]. Requires 64 readable values,
/// count in [1, 64]. Bits at or above count are zero. A packed NaN threshold
/// sends all numeric values left and only routes missing values by nan_right.
template <class T>
inline std::uint64_t right_mask(const T* column,
                                T threshold,
                                bool strict,
                                bool nan_right,
                                unsigned count) noexcept {
  static_assert(std::is_same_v<T, float> || std::is_same_v<T, double>);
#if defined(__AVX512F__) || defined(__AVX2__)
  // Unordered predicates include NaNs directly when they go right.
  const auto compare = [&]<int predicate>() {
    std::uint64_t mask = 0;
#if defined(__AVX512F__)
    if constexpr (std::is_same_v<T, float>) {
      const auto t = _mm512_set1_ps(threshold);
      for (unsigned i = 0; i < 64; i += 16) {
        const auto x = _mm512_loadu_ps(column + i);
        mask |= std::uint64_t(_mm512_cmp_ps_mask(x, t, predicate)) << i;
      }
    } else {
      const auto t = _mm512_set1_pd(threshold);
      for (unsigned i = 0; i < 64; i += 8) {
        const auto x = _mm512_loadu_pd(column + i);
        mask |= std::uint64_t(_mm512_cmp_pd_mask(x, t, predicate)) << i;
      }
    }
#else
    if constexpr (std::is_same_v<T, float>) {
      const auto t = _mm256_set1_ps(threshold);
      for (unsigned i = 0; i < 64; i += 8) {
        const auto x = _mm256_loadu_ps(column + i);
        const auto bits = _mm256_movemask_ps(_mm256_cmp_ps(x, t, predicate));
        mask |= std::uint64_t(bits) << i;
      }
    } else {
      const auto t = _mm256_set1_pd(threshold);
      for (unsigned i = 0; i < 64; i += 4) {
        const auto x = _mm256_loadu_pd(column + i);
        const auto bits = _mm256_movemask_pd(_mm256_cmp_pd(x, t, predicate));
        mask |= std::uint64_t(bits) << i;
      }
    }
#endif
    return mask & (~std::uint64_t{0} >> (64 - count));
  };
  if (std::isnan(threshold)) {
    if (!nan_right) {
      return 0;
    }
    threshold = T{0};
    return compare.template operator()<_CMP_UNORD_Q>();
  }
  if (nan_right) {
    return strict ? compare.template operator()<_CMP_NLT_UQ>()
                  : compare.template operator()<_CMP_NLE_UQ>();
  }
  return strict ? compare.template operator()<_CMP_GE_OQ>()
                : compare.template operator()<_CMP_GT_OQ>();
#else
  std::uint64_t mask = 0;
  for (unsigned i = 0; i < count; ++i) {
    const T x = column[i];
    const bool right =
        std::isnan(x) ? nan_right : (strict ? x >= threshold : x > threshold);
    mask |= std::uint64_t(right) << i;
  }
  return mask;
#endif
}

}  // namespace detail

/// Owns a forest and routes blocks of up to 64 samples through each tree.
template <class T>
class BatchForest {
  static_assert(std::is_same_v<T, float> || std::is_same_v<T, double>);
  using Tree = std::vector<NumericSplit<T>>;
  struct alignas(64) Column {
    T values[64]{};
  };

 public:
  /// Copies trees in input order. Throws invalid_argument for malformed trees,
  /// NaN thresholds or more than INT32_MAX splits in any one tree.
  explicit BatchForest(std::span<const std::vector<NumericSplit<T>>> trees) {
    trees_.reserve(trees.size());
    for (const auto& tree : trees) {
      width_ = std::max(width_, detail::Validate<std::uint32_t, T>(tree, {}));
      trees_.push_back(tree);
    }
  }

  /// Owned buffer capacity in bytes, excluding the object and caller scratch.
  [[nodiscard]] std::size_t size_bytes() const noexcept {
    std::size_t bytes = trees_.capacity() * sizeof(Tree);
    for (const auto& tree : trees_) {
      bytes += tree.capacity() * sizeof(NumericSplit<T>);
    }
    return bytes;
  }

  /// Reusable transpose buffer for one concurrent evaluation.
  class Scratch {
   public:
    /// Allocates space for rows of up to width features.
    explicit Scratch(std::size_t width) : columns_(width) {}

   private:
    friend class BatchForest;
    std::vector<Column> columns_;
  };

  /// Reads exactly count rows of width features and writes original leaf IDs
  /// (0 for constants) to out[sample * tree_count + tree] without allocation.
  /// Finishes nodes with at most cutoff active samples by scalar traversal.
  /// Throws invalid_argument for incorrect span sizes, missing features or
  /// scratch smaller than width. Input and output must not overlap.
  void evaluate(std::span<const T> rows,
                std::size_t count,
                std::size_t width,
                std::span<std::uint32_t> out,
                Scratch& scratch,
                unsigned cutoff = 0) const {
    const auto stride = trees_.size();
    if (width < width_ || scratch.columns_.size() < width ||
        (count &&
         (width > rows.size() / count || stride > out.size() / count)) ||
        rows.size() != count * width || out.size() != count * stride) {
      throw std::invalid_argument("Invalid batch dimensions or scratch size");
    }
    if (!stride) {
      return;
    }
    auto* columns = scratch.columns_.data();
    for (std::size_t base = 0; base < count;) {
      const auto n =
          static_cast<unsigned>(std::min<std::size_t>(64, count - base));
      for (std::size_t f = 0; f < width_; ++f) {
        for (unsigned i = 0; i < n; ++i) {
          columns[f].values[i] = rows[(base + i) * width + f];
        }
      }
      for (std::size_t t = 0; t < stride; ++t) {
        evaluate_tree(trees_[t], columns, n, out.data() + base * stride + t,
                      stride, cutoff);
      }
      base += n;
    }
  }

 private:
  static void evaluate_tree(const Tree& tree,
                            const Column* columns,
                            unsigned count,
                            std::uint32_t* out,
                            std::size_t stride,
                            unsigned cutoff) {
    struct Branch {
      std::int32_t node;
      std::uint64_t active;
    };
    // Pending masks are nonempty and pairwise disjoint, even on a deep chain.
    std::array<Branch, 64> pending;
    pending[0] = {tree.empty() ? ~0 : 0, ~std::uint64_t{0} >> (64 - count)};
    unsigned size = 1;
    while (size) {
      auto [node, active] = pending[--size];
      while (node >= 0 && (!cutoff || static_cast<unsigned>(
                                          std::popcount(active)) > cutoff)) {
        const auto& s = tree[node];
        const auto right =
            active & detail::right_mask(columns[s.feature].values, s.threshold,
                                        s.strict, s.nan_right, count);
        if (right == active) {
          node = s.right;
        } else {
          if (right) {
            pending[size++] = {s.right, right};
            active ^= right;
          }
          node = s.left;
        }
      }
      for (; active; active &= active - 1) {
        const auto i = std::countr_zero(active);
        auto child = node;
        while (child >= 0) {
          const auto& s = tree[child];
          const T x = columns[s.feature].values[i];
          const bool right =
              std::isnan(x) ? s.nan_right
                            : (s.strict ? x >= s.threshold : x > s.threshold);
          child = right ? s.right : s.left;
        }
        out[i * stride] = ~child;
      }
    }
  }

  std::vector<Tree> trees_;
  std::size_t width_ = 0;
};

}  // namespace pixie::decision_tree
