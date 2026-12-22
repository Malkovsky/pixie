#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#if defined(__AVX2__) || defined(__AVX512BW__)
#include <immintrin.h>
#endif

#include "pixie/decision_tree/categorical.h"
#include "pixie/decision_tree/detail/irregular.h"
#include "pixie/decision_tree/detail/validate.h"

namespace pixie::decision_tree {

/// Scores mixed trees over exact, forest-wide 16-bit bins. Connected tiles
/// contain at most K splits (7 or 15), optimized for equiprobable leaves.
template <class T, unsigned K>
class BinnedForest {
  static_assert(std::is_same_v<T, float> || std::is_same_v<T, double>);
  static_assert(K == 7 || K == 15);
  using Bin = std::uint16_t;
  using Mask = std::conditional_t<K == 7, std::uint8_t, Bin>;
  using Cut = std::pair<T, bool>;  // threshold, inclusive
  using Index = std::map<std::pair<std::uint32_t, bool>, Bin>;

  struct Column {
    std::uint32_t source;
    std::vector<Cut> cuts;
    std::vector<std::uint32_t> ids;

    Bin category(std::uint32_t id) const {
      const auto it = std::lower_bound(ids.begin(), ids.end(), id);
      return it != ids.end() && *it == id ? 1 + (it - ids.begin()) : 0;
    }

    Bin encode(T x) const {
      if (cuts.empty()) {
        // Check before truncating, including (-1, 0) in category zero.
        return x > T(-1) && x < T(0x1p32) ? category(std::uint32_t(x)) : 0;
      }
      // At equality only strict comparisons have turned right.
      return std::isnan(x)
                 ? UINT16_MAX
                 : std::lower_bound(cuts.begin(), cuts.end(), Cut{x, true}) -
                       cuts.begin();
    }
  };

  struct Tile {
    Bin column[K + 1]{};
    Bin cut[K + 1]{};
    Mask left_path[K + 1]{};
    Mask nan_left = 0;
    Mask categorical = 0;
    std::uint32_t bitmap = 0;
    std::int32_t next[K + 1]{};  // tile index or complemented payload index

    unsigned numeric(const Bin* row, std::size_t width) const noexcept {
#if defined(__AVX512BW__)
      if (width <= 32) {
        const auto data =
            _mm512_maskz_loadu_epi16(UINT32_MAX >> (32 - width), row);
        const auto indices = _mm512_maskz_loadu_epi16((1u << K) - 1, column);
        const auto x = _mm512_permutexvar_epi16(indices, data);
        const auto y = _mm512_maskz_loadu_epi16((1u << K) - 1, cut);
        return _mm512_cmpgt_epu16_mask(x, y) &
               ~_mm512_mask_cmpeq_epi16_mask(nan_left, x,
                                             _mm512_set1_epi16(-1));
      }
#else
      (void)width;
#endif
#if defined(__AVX2__)
      // Gather individual words: dword gathers can overread the last bin.
      const auto gathered = [&]<std::size_t... I>(std::index_sequence<I...>) {
        return std::array<Bin, K + 1>{row[column[I]]...};
      }(std::make_index_sequence<K>{});
      if constexpr (K == 7) {
        auto x =
            _mm_loadu_si128(reinterpret_cast<const __m128i*>(gathered.data()));
        auto y = _mm_loadu_si128(reinterpret_cast<const __m128i*>(cut));
        auto bits = [](__m128i z) {
          return unsigned(_mm_movemask_epi8(_mm_packs_epi16(z, z)));
        };
        return ~bits(_mm_cmpeq_epi16(_mm_min_epu16(x, y), x)) &
               ~(nan_left & bits(_mm_cmpeq_epi16(x, _mm_set1_epi16(-1))));
      } else {
        auto x = _mm256_loadu_si256(
            reinterpret_cast<const __m256i*>(gathered.data()));
        auto y = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(cut));
        auto bits = [](__m256i z) {
          return unsigned(_mm_movemask_epi8(_mm_packs_epi16(
              _mm256_castsi256_si128(z), _mm256_extracti128_si256(z, 1))));
        };
        return ~bits(_mm256_cmpeq_epi16(_mm256_min_epu16(x, y), x)) &
               ~(nan_left & bits(_mm256_cmpeq_epi16(x, _mm256_set1_epi16(-1))));
      }
#else
      unsigned right = 0;
      for (unsigned i = 0; i < K; ++i) {
        const auto x = row[column[i]];
        if (x > cut[i] && !(x == UINT16_MAX && (nan_left & (1u << i)))) {
          right |= 1u << i;
        }
      }
      return right;
#endif
    }

    // The true exit survives. Each earlier exit diverges from its path at
    // a right turn, so only the left edges of each path need to be stored.
    unsigned first(unsigned right) const noexcept {
#if defined(__AVX512BW__) && defined(__AVX512VL__)
      if constexpr (K == 7) {
        auto paths =
            _mm_loadl_epi64(reinterpret_cast<const __m128i*>(left_path));
        return std::countr_zero(
            _mm_testn_epi8_mask(paths, _mm_set1_epi8(right)));
      } else {
        auto paths =
            _mm256_loadu_si256(reinterpret_cast<const __m256i*>(left_path));
        return std::countr_zero(
            _mm256_testn_epi16_mask(paths, _mm256_set1_epi16(right)));
      }
#elif defined(__AVX2__)
      if constexpr (K == 7) {
        auto paths =
            _mm_loadl_epi64(reinterpret_cast<const __m128i*>(left_path));
        auto hits = _mm_cmpeq_epi8(_mm_and_si128(paths, _mm_set1_epi8(right)),
                                   _mm_setzero_si128());
        return std::countr_zero(unsigned(_mm_movemask_epi8(hits)));
      } else {
        auto paths =
            _mm256_loadu_si256(reinterpret_cast<const __m256i*>(left_path));
        auto hits = _mm256_cmpeq_epi16(
            _mm256_and_si256(paths, _mm256_set1_epi16(right)),
            _mm256_setzero_si256());
        return std::countr_zero(unsigned(_mm256_movemask_epi8(hits))) / 2;
      }
#else
      unsigned i = 0;
      while (left_path[i] & right) {
        ++i;
      }
      return i;
#endif
    }
  };

  std::vector<Column> columns_;
  std::vector<Tile> tiles_;
  std::vector<std::int32_t> roots_;
  std::vector<double> values_;
  std::vector<std::size_t> offsets_;
  std::vector<std::uint64_t> bits_;
  std::size_t width_ = 0;

 public:
  /// Copies the trees and double payloads in source leaf ID order. A constant
  /// tree has one payload. Throws invalid_argument for malformed topology,
  /// mismatched sizes, UINT32_MAX features or NaN numerical thresholds.
  /// Throws length_error above 65536 encoded columns, 65534 distinct
  /// (threshold, strict) pairs or 65535 distinct category IDs per source,
  /// or INT32_MAX total leaves. Categorical flags and thresholds are ignored.
  BinnedForest(const std::vector<std::vector<MixedSplit<T>>>& trees,
               const std::vector<std::vector<double>>& values) {
    if (trees.size() != values.size()) {
      throw std::invalid_argument("Mismatched tree and payload counts");
    }
    Index indices;
    std::size_t leaves = 0;
    for (std::size_t i = 0; i < trees.size(); ++i) {
      if (values[i].size() != trees[i].size() + 1) {
        throw std::invalid_argument("Wrong leaf value count");
      }
      if (values[i].size() > INT32_MAX - leaves) {
        throw std::length_error("Too many leaves");
      }
      leaves += values[i].size();
      for (const auto& [s, ids] : trees[i]) {
        if (s.feature == UINT32_MAX ||
            (ids.empty() && std::isnan(s.threshold))) {
          throw std::invalid_argument("Invalid feature or threshold");
        }
        auto [it, added] =
            indices.try_emplace({s.feature, ids.empty()}, columns_.size());
        if (added) {
          if (columns_.size() > UINT16_MAX) {
            throw std::length_error("Too many columns");
          }
          columns_.push_back({s.feature, {}, {}});
        }
        auto& col = columns_[it->second];
        if (ids.empty()) {
          col.cuts.emplace_back(s.threshold, !s.strict);
        } else {
          col.ids.insert(col.ids.end(), ids.begin(), ids.end());
        }
      }
    }
    auto compact = [](auto& v) {
      std::sort(v.begin(), v.end());
      v.erase(std::unique(v.begin(), v.end()), v.end());
      v.shrink_to_fit();
    };
    for (auto& col : columns_) {
      compact(col.cuts);
      compact(col.ids);
      if (col.cuts.size() >= UINT16_MAX || col.ids.size() > UINT16_MAX) {
        throw std::length_error("Too many bins");
      }
    }
    values_.reserve(leaves);
    roots_.reserve(trees.size());
    for (std::size_t i = 0; i < trees.size(); ++i) {
      compile(trees[i], indices);
      values_.insert(values_.end(), values[i].begin(), values[i].end());
    }
    tiles_.shrink_to_fit();
    offsets_.shrink_to_fit();
    bits_.shrink_to_fit();
  }

  /// Owned buffer capacity in bytes, including dictionaries, masks and values.
  [[nodiscard]] std::size_t size_bytes() const noexcept {
    auto bytes = columns_.capacity() * sizeof(Column) +
                 tiles_.capacity() * sizeof(Tile) +
                 roots_.capacity() * sizeof(std::int32_t) +
                 values_.capacity() * sizeof(double) +
                 offsets_.capacity() * sizeof(std::size_t) +
                 bits_.capacity() * sizeof(std::uint64_t);
    for (const auto& col : columns_) {
      bytes += col.cuts.capacity() * sizeof(Cut) +
               col.ids.capacity() * sizeof(std::uint32_t);
    }
    return bytes;
  }

  /// Number of words per encoded row, one per distinct (feature, kind).
  [[nodiscard]] std::size_t bin_count() const noexcept {
    return columns_.size();
  }

  /// Encodes count rows of width raw elements into count * bin_count() words,
  /// both row-major. Throws invalid_argument for missing features or inexact
  /// sizes. Spans must not overlap and are not retained. No allocation.
  void prepare(std::span<const T> rows,
               std::size_t count,
               std::size_t width,
               std::span<Bin> bins) const {
    if (width < width_ || !fits(rows.size(), count, width) ||
        !fits(bins.size(), count, bin_count())) {
      throw std::invalid_argument("Invalid binned batch dimensions");
    }
    if (columns_.empty()) {
      return;
    }
    std::size_t pos = 0;
    for (std::size_t i = 0; i < count; ++i) {
      for (const auto& col : columns_) {
        bins[pos++] = col.encode(rows[i * width + col.source]);
      }
    }
  }

  /// Overwrites each output with the double sum in original tree order (zero
  /// for an empty forest). Bins must come from prepare on this forest. Throws
  /// invalid_argument unless bins.size() == out.size() * bin_count(). Spans
  /// must not overlap and are not retained. Positive group sizes use stack
  /// space proportional to Trees * Samples. No allocation.
  template <unsigned Trees, unsigned Samples>
  void score(std::span<const Bin> bins, std::span<double> out) const {
    static_assert(Trees && Samples);
    if (!fits(bins.size(), out.size(), bin_count())) {
      throw std::invalid_argument("Invalid score dimensions");
    }
    std::size_t i = 0;
    for (; out.size() - i >= Samples; i += Samples) {
      batch<Trees, Samples>(bins.data() + i * bin_count(), out.data() + i);
    }
    for (; i < out.size(); ++i) {
      batch<Trees, 1>(bins.data() + i * bin_count(), out.data() + i);
    }
  }

  /// Overwrites each output with the double sum in original tree order (zero
  /// for an empty forest). Bins must be row-major from prepare on this forest.
  /// Throws invalid_argument unless bins.size() == out.size() * bin_count()
  /// and scratch.size() >= 32 * bin_count(), even for an empty batch. Spans
  /// must not overlap and are not retained. No allocation.
  /// Each tile processes up to 32 rows together. Groups with at most cutoff
  /// live rows finish one row at a time (zero disables this fallback).
  void score_samples(std::span<const Bin> bins,
                     std::span<double> out,
                     std::span<Bin> scratch,
                     unsigned cutoff = 0) const {
    const auto width = bin_count();
    if (!fits(bins.size(), out.size(), width) || scratch.size() < 32 * width) {
      throw std::invalid_argument("Invalid sample score dimensions");
    }
    while (!out.empty()) {
      const auto count = std::min<std::size_t>(32, out.size());
      if (count > cutoff) {
        for (std::size_t c = 0; c < width; ++c) {
          auto* column = scratch.data() + 32 * c;
          for (unsigned s = 0; s < count; ++s) {
            column[s] = bins[s * width + c];
          }
          std::fill(column + count, column + 32, 0);
        }
      }
      std::fill_n(out.data(), count, 0.0);
      for (auto root : roots_) {
        sample_tree(root, UINT32_MAX >> (32 - count), bins.data(),
                    scratch.data(), out.data(), cutoff);
      }
      bins = bins.subspan(count * width);
      out = out.subspan(count);
    }
  }

 private:
  static bool fits(std::size_t size,
                   std::size_t count,
                   std::size_t width) noexcept {
    return (!count || width <= size / count) && size == count * width;
  }

  void compile(const std::vector<MixedSplit<T>>& tree, const Index& indices) {
    const auto base = std::int32_t(values_.size());
    if (tree.empty()) {
      roots_.push_back(~base);
      return;
    }
    std::vector<NumericSplit<T>> splits;
    splits.reserve(tree.size());
    for (const auto& [s, ids] : tree) {
      splits.push_back(s);
      if (!ids.empty()) {
        splits.back().threshold = 0;
      }
    }
    width_ = std::max(width_, detail::Validate<std::uint32_t, T>(splits, {}));
    const auto [choices, count] = detail::partition_tiles<K, T>(splits, {});
    const auto root = tiles_.size();
    roots_.push_back(root);
    std::vector<std::int32_t> pending{0};
    pending.reserve(count);
    for (std::size_t j = 0; j < pending.size(); ++j) {
      auto& tile = tiles_.emplace_back();
      tile.bitmap = offsets_.size();
      unsigned lanes = 0, exits = 0;
      // Recursion stays inside a single tile, even for deep input trees.
      auto emit = [&](auto&& self, std::int32_t node, unsigned n,
                      unsigned path) -> void {
        if (!n) {
          tile.left_path[exits] = path;
          if (node < 0) {
            tile.next[exits] = ~(base + (~node));
          } else {
            tile.next[exits] = root + pending.size();
            pending.push_back(node);
          }
          ++exits;
          return;
        }
        const auto& [s, ids] = tree[node];
        const unsigned lane = lanes++;
        const auto index = indices.at({s.feature, ids.empty()});
        tile.column[lane] = index;
        const auto& col = columns_[index];
        if (ids.empty()) {
          tile.cut[lane] = std::lower_bound(col.cuts.begin(), col.cuts.end(),
                                            Cut{s.threshold, !s.strict}) -
                           col.cuts.begin();
          if (!s.nan_right) {
            tile.nan_left |= 1u << lane;
          }
        } else {
          tile.cut[lane] = UINT16_MAX;  // suppress the numerical comparison
          tile.categorical |= 1u << lane;
          const auto offset = bits_.size();
          offsets_.push_back(offset);
          bits_.resize(offset + 1 + col.ids.size() / 64);
          for (auto id : ids) {
            const auto code = col.category(id);
            bits_[offset + code / 64] |= std::uint64_t{1} << (code % 64);
          }
        }
        const auto left = choices[node][n];
        self(self, s.left, left, path | (1u << lane));
        self(self, s.right, n - 1 - left, path);
      };
      emit(emit, pending[j], choices[pending[j]][0], 0);
    }
  }

  std::int32_t step(std::int32_t node, const Bin* row) const noexcept {
    const auto& tile = tiles_[node];
    unsigned right = tile.numeric(row, bin_count());
    auto offset = tile.bitmap;
    for (unsigned mask = tile.categorical; mask; mask &= mask - 1) {
      const unsigned lane = std::countr_zero(mask);
      const auto code = row[tile.column[lane]];
      const auto word = bits_[offsets_[offset++] + code / 64];
      right |= unsigned(1 - ((word >> (code % 64)) & 1)) << lane;
    }
    return tile.next[tile.first(right)];
  }

  static std::uint32_t numeric_right(const Bin* column,
                                     Bin cut,
                                     bool nan_left) noexcept {
#if defined(__AVX512BW__)
    const auto x = _mm512_loadu_si512(column);
    auto right = _mm512_cmpgt_epu16_mask(x, _mm512_set1_epi16(cut));
    if (nan_left) {
      right &= ~_mm512_cmpeq_epi16_mask(x, _mm512_set1_epi16(-1));
    }
    return right;
#elif defined(__AVX2__)
    const auto y = _mm256_set1_epi16(cut);
    auto left = [&](const Bin* p) {
      const auto x = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p));
      auto le = _mm256_cmpeq_epi16(_mm256_min_epu16(x, y), x);
      if (nan_left) {
        le = _mm256_or_si256(le, _mm256_cmpeq_epi16(x, _mm256_set1_epi16(-1)));
      }
      return le;
    };
    // Packing interleaves the two halves in 8-row chunks.
    const auto packed = _mm256_packs_epi16(left(column), left(column + 16));
    return ~_mm256_movemask_epi8(_mm256_permute4x64_epi64(packed, 0xd8));
#else
    std::uint32_t right = 0;
    for (unsigned i = 0; i < 32; ++i) {
      const auto x = column[i];
      right |= std::uint32_t(x > cut && !(nan_left && x == UINT16_MAX)) << i;
    }
    return right;
#endif
  }

  static std::uint32_t category_right(const Bin* column,
                                      const std::uint64_t* bitmap,
                                      std::size_t ids,
                                      std::uint32_t live) noexcept {
    // Code zero is reserved, so ids is also the largest possible code.
#if defined(__AVX512BW__)
    if (ids < 512) {
      const auto table =
          _mm512_maskz_loadu_epi64(0xff >> (7 - ids / 64), bitmap);
      const auto x = _mm512_loadu_si512(column);
      const auto words =
          _mm512_permutexvar_epi16(_mm512_srli_epi16(x, 4), table);
      const auto bit = _mm512_sllv_epi16(
          _mm512_set1_epi16(1), _mm512_and_si512(x, _mm512_set1_epi16(15)));
      return _mm512_testn_epi16_mask(words, bit);
    }
#elif defined(__AVX2__)
    if (ids < 128) {
      const auto table = _mm256_broadcastsi128_si256(
          _mm_set_epi64x(ids < 64 ? 0 : bitmap[1], bitmap[0]));
      const auto* p = reinterpret_cast<const __m256i*>(column);
      const auto packed =
          _mm256_packus_epi16(_mm256_loadu_si256(p), _mm256_loadu_si256(p + 1));
      const auto x = _mm256_permute4x64_epi64(packed, 0xd8);
      const auto index =
          _mm256_and_si256(_mm256_srli_epi16(x, 3), _mm256_set1_epi8(15));
      const auto bit =
          _mm256_shuffle_epi8(_mm256_set1_epi64x(0x8040201008040201ULL),
                              _mm256_and_si256(x, _mm256_set1_epi8(7)));
      const auto hit = _mm256_and_si256(_mm256_shuffle_epi8(table, index), bit);
      return _mm256_movemask_epi8(
          _mm256_cmpeq_epi8(hit, _mm256_setzero_si256()));
    }
#else
    (void)ids;
#endif
    std::uint32_t right = 0;
    for (; live; live &= live - 1) {
      const auto i = std::countr_zero(live);
      const auto code = column[i];
      right |= std::uint32_t(1 - ((bitmap[code / 64] >> (code % 64)) & 1)) << i;
    }
    return right;
  }

  void sample_tree(std::int32_t root,
                   std::uint32_t rows,
                   const Bin* bins,
                   const Bin* scratch,
                   double* out,
                   unsigned cutoff) const noexcept {
    // Pending masks are nonempty and disjoint, independent of tree depth.
    struct Group {
      std::int32_t node;
      std::uint32_t live;
    } pending[32];
    pending[0] = {root, rows};
    unsigned size = 1;
    while (size) {
      auto [node, live] = pending[--size];
      if (node < 0 || (cutoff && unsigned(std::popcount(live)) <= cutoff)) {
        for (; live; live &= live - 1) {
          const auto s = std::countr_zero(live);
          auto next = node;
          while (next >= 0) {
            next = step(next, bins + s * bin_count());
          }
          out[s] += values_[~next];
        }
        continue;
      }
      const auto& tile = tiles_[node];
      auto offset = tile.bitmap;
      std::uint32_t right[K];
      for (unsigned i = 0; i < K; ++i) {
        const auto c = tile.column[i];
        const auto* column = scratch + 32 * c;
        if (tile.categorical & (1u << i)) {
          right[i] = category_right(column, bits_.data() + offsets_[offset++],
                                    columns_[c].ids.size(), live);
        } else {
          right[i] =
              numeric_right(column, tile.cut[i], tile.nan_left & (1u << i));
        }
      }
      // As in first(), the first surviving exit wins. The final path has
      // no left edges and consumes all remaining rows before any padding.
      for (unsigned e = 0; live; ++e) {
        auto take = live;
        for (unsigned path = tile.left_path[e]; path; path &= path - 1) {
          take &= ~right[std::countr_zero(path)];
        }
        if (take) {
          pending[size++] = {tile.next[e], take};
          live ^= take;
        }
      }
    }
  }

  template <unsigned Trees, unsigned Samples>
  void batch(const Bin* rows, double* out) const noexcept {
    double sum[Samples]{};
    for (std::size_t t = 0; t < roots_.size(); t += Trees) {
      const auto count = std::min<std::size_t>(Trees, roots_.size() - t);
      std::int32_t nodes[Trees][Samples];
      for (std::size_t i = 0; i < count; ++i) {
        std::fill_n(nodes[i], Samples, roots_[t + i]);
      }
      // Advance every independent chain once per round. Keep finished leaf
      // references in place until the group can retire in source order.
      bool more;
      do {
        more = false;
        for (std::size_t i = 0; i < count; ++i) {
          for (unsigned s = 0; s < Samples; ++s) {
            auto& node = nodes[i][s];
            if (node >= 0) {
              node = step(node, rows + s * bin_count());
              more |= node >= 0;
            }
          }
        }
      } while (more);
      for (std::size_t i = 0; i < count; ++i) {
        for (unsigned s = 0; s < Samples; ++s) {
          sum[s] += values_[~nodes[i][s]];
        }
      }
    }
    std::copy_n(sum, Samples, out);
  }
};

}  // namespace pixie::decision_tree
