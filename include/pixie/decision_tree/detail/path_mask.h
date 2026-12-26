#pragma once

#include <algorithm>
#include <bit>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#if defined(__AVX512F__) || defined(__AVX2__) || defined(__SSE2__)
#include <immintrin.h>
#elif defined(__aarch64__) && defined(__ARM_NEON)
#include <arm_neon.h>
#endif

#include "pixie/decision_tree/detail/validate.h"

namespace pixie::decision_tree::detail {

/// Single-row scoring for mixed trees with at most 32 leaves. Each feature
/// bin stores one exclusion mask per tree. This favors forests that reuse
/// thresholds and category IDs across trees. Rows and thresholds use T;
/// leaf values and sums use double.
template <class T>
  requires(std::same_as<T, float> || std::same_as<T, double>)
class PathMaskForest {
  using Mask = std::uint32_t;
  struct Rule {
    std::size_t tree;
    Mask left;
    const MixedSplit<T>* node;
  };
  using Groups = std::map<std::pair<std::uint32_t, bool>, std::vector<Rule>>;
  // Strict cuts precede inclusive cuts at the same threshold.
  using Cut = std::pair<T, bool>;

  struct Table {
    std::uint32_t feature;
    bool has_nan_right = false;
    std::size_t nan_bin = 0;
    // Nonzero when categories maps IDs directly to one-based bins.
    std::uint16_t other_bin = 0;
    std::vector<Cut> cuts;
    std::vector<std::uint32_t> categories;
    std::vector<Mask> masks;

    // One-based bin numbers. Zero means no left subtree is excluded.
    std::size_t bin(T x) const {
      if (!categories.empty()) {
        if (nan_bin && std::isnan(x)) {
          return nan_bin;
        }
        // Truncation maps (-1, 0) to zero. Unlike UINT32_MAX, 2^32 is
        // exact in both precisions. Compare IDs only as integers.
        if (x > T(-1) && x < T(0x1p32)) {
          const auto id = static_cast<std::uint32_t>(x);
          if (other_bin) {
            return id < categories.size() ? categories[id] : other_bin;
          }
          auto it = std::lower_bound(categories.begin(), categories.end(), id);
          if (it != categories.end() && *it == id) {
            return it - categories.begin() + 1;
          }
        }
        return other_bin ? other_bin : categories.size() + 1;
      }
      if (std::isnan(x)) {
        return has_nan_right ? cuts.size() + 1 : 0;
      }
      return std::lower_bound(cuts.begin(), cuts.end(), Cut{x, true}) -
             cuts.begin();
    }
  };

  std::size_t width_ = 0;
  std::vector<Table> tables_;
  std::vector<std::size_t> offsets_;
  std::vector<double> values_;

  static void exclude(Mask* dst, const Mask* src, std::size_t n) {
    std::size_t i = 0;
#if defined(__AVX512F__)
    for (; i + 16 <= n; i += 16) {
      _mm512_storeu_si512(dst + i,
                          _mm512_or_si512(_mm512_loadu_si512(dst + i),
                                          _mm512_loadu_si512(src + i)));
    }
#elif defined(__AVX2__)
    for (; i + 8 <= n; i += 8) {
      auto* out = reinterpret_cast<__m256i*>(dst + i);
      auto* in = reinterpret_cast<const __m256i*>(src + i);
      _mm256_storeu_si256(out, _mm256_or_si256(_mm256_loadu_si256(out),
                                               _mm256_loadu_si256(in)));
    }
#endif
#if defined(__SSE2__) && !defined(__AVX512F__)
    for (; i + 4 <= n; i += 4) {
      auto* out = reinterpret_cast<__m128i*>(dst + i);
      auto* in = reinterpret_cast<const __m128i*>(src + i);
      const auto mask = _mm_or_si128(_mm_loadu_si128(out), _mm_loadu_si128(in));
      _mm_storeu_si128(out, mask);
    }
#elif defined(__aarch64__) && defined(__ARM_NEON)
    for (; i + 4 <= n; i += 4) {
      vst1q_u32(dst + i, vorrq_u32(vld1q_u32(dst + i), vld1q_u32(src + i)));
    }
#endif
    for (; i < n; ++i) {
      dst[i] |= src[i];
    }
  }

 public:
  /// Copies each tree and its n+1 values indexed by original leaf ID. An
  /// empty tree has one value. Throws invalid_argument for malformed trees,
  /// mismatched value counts, UINT32_MAX features or NaN numeric thresholds.
  /// Throws length_error for more than 31 splits or an oversized bin table.
  /// mask_bytes bounds the combined exclusion arrays, excluding dictionaries.
  PathMaskForest(std::span<const std::vector<MixedSplit<T>>> trees,
                 std::span<const std::vector<double>> leaf_values,
                 std::size_t mask_bytes = SIZE_MAX) {
    if (trees.size() != leaf_values.size()) {
      throw std::invalid_argument("Mismatched tree and value counts");
    }
    Groups groups;
    const auto count = trees.size();
    offsets_.reserve(count);
    std::size_t total = 0;
    for (std::size_t t = 0; t < count; ++t) {
      if (trees[t].size() > 31) {
        throw std::length_error("Path masks support at most 32 leaves");
      }
      if (leaf_values[t].size() != trees[t].size() + 1) {
        throw std::invalid_argument("Invalid leaf value count");
      }
      total += leaf_values[t].size();
    }
    values_.reserve(total);
    for (std::size_t t = 0; t < count; ++t) {
      const auto& tree = trees[t];
      std::vector<NumericSplit<T>> splits;
      splits.reserve(tree.size());
      for (const auto& [split, categories] : tree) {
        if (split.feature == UINT32_MAX) {
          throw std::invalid_argument("Invalid feature");
        }
        auto& s = splits.emplace_back(split);
        if (!categories.empty()) {
          s.threshold = 0;
        }
      }
      width_ = std::max(width_, Validate<T>(splits));
      offsets_.push_back(values_.size());
      auto visit = [&](auto& self, std::int32_t i) -> Mask {
        if (i < 0) {
          const auto bit = Mask{1} << (values_.size() - offsets_.back());
          values_.push_back(leaf_values[t][~i]);
          return bit;
        }
        const auto& node = tree[i];
        const auto left = self(self, node.split.left);
        groups[{node.split.feature, !node.categories.empty()}].push_back(
            {t, left, &node});
        return left | self(self, node.split.right);
      };
      visit(visit, tree.empty() ? -1 : 0);
    }

    tables_ = build_tables(groups, count, mask_bytes);
  }

 private:
  static std::vector<Table> build_tables(const Groups& groups,
                                         std::size_t count,
                                         std::size_t mask_bytes = SIZE_MAX) {
    std::vector<Table> tables;
    tables.reserve(groups.size());
    for (const auto& [key, rules] : groups) {
      auto& table = tables.emplace_back();
      table.feature = key.first;
      const bool categorical = key.second;
      auto& ids = table.categories;
      auto& cuts = table.cuts;
      for (const auto& rule : rules) {
        const auto* node = rule.node;
        if (categorical) {
          ids.insert(ids.end(), node->categories.begin(),
                     node->categories.end());
          if (node->split.category_nan_left) {
            table.nan_bin = 1;
          }
        } else {
          cuts.emplace_back(node->split.threshold, !node->split.strict);
          table.has_nan_right |= node->split.nan_right;
        }
      }
      auto deduplicate = [](auto& v) {
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
        v.shrink_to_fit();
      };
      deduplicate(ids);
      deduplicate(cuts);
      if (table.nan_bin) {
        table.nan_bin = ids.size() + 2;
      }
      const auto bins = categorical ? ids.size() + 1 + (table.nan_bin != 0)
                                    : cuts.size() + table.has_nan_right;
      if (bins > table.masks.max_size() / count ||
          bins > mask_bytes / sizeof(Mask) / count) {
        throw std::length_error("Path mask table too large");
      }
      mask_bytes -= bins * count * sizeof(Mask);
      table.masks.resize(bins * count);
      for (auto [t, left, node] : rules) {
        auto* masks = table.masks.data() + t;
        if (categorical) {
          auto set = node->categories;
          std::sort(set.begin(), set.end());
          for (std::size_t i = 0; i < ids.size(); ++i) {
            if (!std::binary_search(set.begin(), set.end(), ids[i])) {
              masks[i * count] |= left;
            }
          }
          masks[ids.size() * count] |= left;
          if (table.nan_bin && !node->split.category_nan_left) {
            masks[(ids.size() + 1) * count] |= left;
          }
        } else {
          const auto& s = node->split;
          const auto cut = std::lower_bound(cuts.begin(), cuts.end(),
                                            Cut{s.threshold, !s.strict});
          masks[(cut - cuts.begin()) * count] |= left;
          if (s.nan_right) {
            masks[cuts.size() * count] |= left;
          }
        }
      }
      // Keep the sorted IDs for sparse domains. Bound the direct map to
      // twice the ID storage without expanding the per-tree masks.
      if (categorical && ids.size() < UINT16_MAX &&
          ids.back() < 2 * ids.size()) {
        table.other_bin = static_cast<std::uint16_t>(ids.size() + 1);
        std::vector<std::uint32_t> direct(ids.back() + 1, table.other_bin);
        for (std::size_t i = 0; i < ids.size(); ++i) {
          direct[ids[i]] = static_cast<std::uint32_t>(i + 1);
        }
        ids.swap(direct);
      }
      // Crossing a cut rules out its left subtree for every higher bin.
      for (std::size_t i = 1; i < cuts.size(); ++i) {
        exclude(table.masks.data() + i * count,
                table.masks.data() + (i - 1) * count, count);
      }
    }
    return tables;
  }

  static std::size_t table_bytes(const std::vector<Table>& tables) noexcept {
    auto bytes = tables.capacity() * sizeof(Table);
    for (const auto& table : tables) {
      bytes += table.cuts.capacity() * sizeof(Cut) +
               table.categories.capacity() * sizeof(std::uint32_t) +
               table.masks.capacity() * sizeof(Mask);
    }
    return bytes;
  }

#if defined(__AVX512F__) || defined(__AVX2__) || \
    (defined(__aarch64__) && defined(__ARM_NEON))
  static void reduce_bins(Mask* failed,
                          const Mask* const* sources,
                          std::size_t used,
                          std::size_t n) {
    // Only the tail needs a separate zero fill.
    std::size_t k = 0;
    for (; k + 32 <= n; k += 32) {
#if defined(__AVX512F__)
      __m512i masks[2]{};
      for (std::size_t j = 0; j < used; ++j) {
        const auto* in = sources[j] + k;
        for (int i = 0; i < 2; ++i) {
          masks[i] = _mm512_or_si512(masks[i], _mm512_loadu_si512(in + 16 * i));
        }
      }
      for (int i = 0; i < 2; ++i) {
        _mm512_store_si512(failed + k + 16 * i, masks[i]);
      }
#elif defined(__AVX2__)
      auto* out = reinterpret_cast<__m256i*>(failed + k);
      __m256i masks[4]{};
      for (std::size_t j = 0; j < used; ++j) {
        const auto* in = reinterpret_cast<const __m256i*>(sources[j] + k);
        for (int i = 0; i < 4; ++i) {
          masks[i] = _mm256_or_si256(masks[i], _mm256_loadu_si256(in + i));
        }
      }
      for (int i = 0; i < 4; ++i) {
        _mm256_store_si256(out + i, masks[i]);
      }
#else
      uint32x4_t masks[8]{};
      for (std::size_t j = 0; j < used; ++j) {
        const Mask* in = sources[j] + k;
        for (int i = 0; i < 8; ++i) {
          masks[i] = vorrq_u32(masks[i], vld1q_u32(in + 4 * i));
        }
      }
      for (int i = 0; i < 8; ++i) {
        vst1q_u32(failed + k + 4 * i, masks[i]);
      }
#endif
    }
    if (k != n) {
      std::fill_n(failed + k, n - k, 0);
      for (std::size_t j = 0; j < used; ++j) {
        exclude(failed + k, sources[j] + k, n - k);
      }
    }
  }
#endif

  // failed must be 64-byte aligned. Each bin has count lanes, of which
  // this call combines [base, base + n).
  static void combine(std::span<const Table> tables,
                      std::span<const T> row,
                      std::size_t count,
                      std::size_t base,
                      std::size_t n,
                      Mask* failed) {
#if defined(__AVX512F__) || defined(__AVX2__) || \
    (defined(__aarch64__) && defined(__ARM_NEON))
    constexpr std::size_t capacity = 32;
    const Mask* sources[capacity];
    std::size_t used = 0;
#else
    std::fill_n(failed, n, 0);
#endif
    for (const auto& table : tables) {
      const auto bin = table.bin(row[table.feature]);
      if (bin != 0) {
        const auto* src = table.masks.data() + (bin - 1) * count + base;
#if defined(__AVX512F__) || defined(__AVX2__) || \
    (defined(__aarch64__) && defined(__ARM_NEON))
        if (used < capacity) {
          sources[used++] = src;
          if (used == capacity) {
            reduce_bins(failed, sources, used, n);
          }
          continue;
        }
#endif
        exclude(failed, src, n);
      }
    }
#if defined(__AVX512F__) || defined(__AVX2__) || \
    (defined(__aarch64__) && defined(__ARM_NEON))
    if (used < capacity) {
      reduce_bins(failed, sources, used, n);
    }
#endif
  }

 public:
  /// Owned buffer capacity, including all bin tables and leaf values, but
  /// excluding the object itself, allocator overhead and construction scratch.
  std::size_t size_bytes() const noexcept {
    return table_bytes(tables_) + offsets_.capacity() * sizeof(std::size_t) +
           values_.capacity() * sizeof(double);
  }

  /// Returns the raw sum in input tree order, or zero for an empty forest.
  /// Borrows row only for this call. Throws invalid_argument for a short row.
  double evaluate(std::span<const T> row) const {
    double sum = 0;
    visit(row, [&](double value) { sum += value; });
    return sum;
  }

  /// Calls emit once per selected payload, in tree order. Borrows row only
  /// for this call and throws invalid_argument for a short row.
  template <class Emit>
  void visit(std::span<const T> row, Emit emit) const {
    if (row.size() < width_) {
      throw std::invalid_argument("Short input row");
    }
    constexpr std::size_t block = 1024;
    const auto count = offsets_.size();
    for (std::size_t base = 0; base < count; base += block) {
      const auto n = std::min(block, count - base);
      alignas(64) Mask failed[block];
      combine(tables_, row, count, base, n, failed);
      // The reached leaf survives. Every earlier DFS leaf diverged at a
      // failed left turn, so only the first surviving bit matters.
      for (std::size_t i = 0; i < n; ++i) {
        emit(values_[offsets_[base + i] + std::countr_one(failed[i])]);
      }
    }
  }
};

}  // namespace pixie::decision_tree::detail
