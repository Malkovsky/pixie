#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <map>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#if defined(__AVX512BW__) || defined(__AVX2__)
#include <immintrin.h>
#endif

#include "pixie/decision_tree/categorical.h"
#include "pixie/decision_tree/detail/validate.h"

namespace pixie::decision_tree {

template <class T>
class PackedBottomForest;

/// Experimental mixed forest. Each postorder instruction selects between two
/// earlier vectors of leaf IDs across samples. The instruction stream uses 90
/// bytes per 15 splits for either precision. Separate buffers hold feature
/// cuts, shared immutable bitmaps and 32 double payload slots per tree.
template <class T>
class BottomUpForest {
  friend class PackedBottomForest<T>;
  static_assert(std::is_same_v<T, float> || std::is_same_v<T, double>);
  using Byte = std::uint8_t;
  using Cut = std::pair<T, bool>;  // threshold, inclusive
  static constexpr unsigned kColumns = 64;
  static constexpr unsigned kLeaves = 32;

  struct Column {
    std::uint32_t source;
    unsigned extent;
    std::vector<Cut> cuts;
    bool nan_bin = false;

    unsigned rank(T x) const {
      if (cuts.empty()) {
        // Truncate only after checking the range. (-1, 0) maps to ID 0.
        if (nan_bin && std::isnan(x)) {
          return extent - 1;
        }
        return x > T(-1) && x < T(extent - nan_bin) ? unsigned(x) : 512;
      }
      if (std::isnan(x)) {
        return extent - 1;
      }
      // At equality count strict cuts but not inclusive cuts. This also
      // distinguishes two comparisons at the same representable threshold.
      return std::lower_bound(cuts.begin(), cuts.end(), Cut{x, true}) -
             cuts.begin();
    }
  };

  struct Op {
    Byte left, right, column, high;
    std::uint16_t low;
    unsigned offset() const { return (unsigned(high) << 16) | low; }
  };
  static_assert(sizeof(Op) == 6);

  struct Tree {
    double values[kLeaves]{};
    unsigned count;
  };

  std::vector<Column> columns_;
  std::vector<Tree> trees_;
  std::vector<Op> ops_;
  std::vector<Byte> pool_;
  std::size_t width_ = 0;
  bool wide_ = false;

 public:
  /// Copies trees and their payloads in original leaf ID order. An empty tree
  /// has one payload. Throws invalid_argument for invalid NumericSplit
  /// topology, mismatched sizes, UINT32_MAX features or NaN numerical
  /// thresholds. Throws length_error above 32 leaves per tree, 64 (source,
  /// kind) pairs, category ID 511, 510 distinct (threshold, strict) pairs per
  /// source or 16 MiB of bitmap data. Categorical thresholds and flags are
  /// ignored.
  BottomUpForest(std::span<const std::vector<MixedSplit<T>>> trees,
                 std::span<const std::vector<double>> leaf_values) {
    if (trees.size() != leaf_values.size()) {
      throw std::invalid_argument("Mismatched tree and payload counts");
    }
    std::map<std::pair<std::uint32_t, bool>, unsigned> indices;
    std::size_t total = 0;
    trees_.reserve(trees.size());
    for (std::size_t i = 0; i < trees.size(); ++i) {
      const auto& tree = trees[i];
      if (tree.size() >= kLeaves) {
        throw std::length_error("Too many leaves");
      }
      if (leaf_values[i].size() != tree.size() + 1) {
        throw std::invalid_argument("Wrong leaf value count");
      }
      NumericSplit<T> splits[kLeaves];
      for (std::size_t j = 0; j < tree.size(); ++j) {
        const auto& [s, ids] = tree[j];
        splits[j] = s;
        if (s.feature == UINT32_MAX) {
          throw std::invalid_argument("Invalid feature");
        }
        auto [it, added] =
            indices.try_emplace({s.feature, ids.empty()}, columns_.size());
        if (added) {
          if (columns_.size() == kColumns) {
            throw std::length_error("Too many feature columns");
          }
          columns_.push_back({s.feature, 0, {}});
        }
        auto& col = columns_[it->second];
        if (ids.empty()) {
          col.cuts.emplace_back(s.threshold, !s.strict);
        } else {
          splits[j].threshold = 0;
          const auto last = *std::max_element(ids.begin(), ids.end());
          if (last >= 512) {
            throw std::length_error("Category ID exceeds bitmap");
          }
          col.extent = std::max(col.extent, unsigned(last) + 1);
          col.nan_bin |= s.category_nan_left;
        }
      }
      width_ = std::max(width_, detail::Validate<std::uint32_t, T>(
                                    {splits, tree.size()}, {}));
      auto& compiled = trees_.emplace_back();
      compiled.count = tree.size();
      std::copy(leaf_values[i].begin(), leaf_values[i].end(), compiled.values);
      total += tree.size();
    }
    for (auto& col : columns_) {
      auto& cuts = col.cuts;
      if (!cuts.empty()) {
        std::sort(cuts.begin(), cuts.end());
        cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
        if (cuts.size() > 510) {
          throw std::length_error("Too many numerical cuts");
        }
        cuts.shrink_to_fit();
        col.extent = cuts.size() + 2;  // one more interval than cuts, plus NaN
      }
      if (col.nan_bin && ++col.extent > 512) {
        throw std::length_error("Category NaN bin exceeds bitmap");
      }
      wide_ |= col.extent > 32;
    }

    // Narrow bitmaps broadcast a word. Wide bitmaps need only the bytes
    // addressable by this column, plus one final guard for 64-byte loads.
    using Bitmap = std::array<Byte, 64>;
    std::map<std::pair<unsigned, Bitmap>, unsigned> offsets;
    ops_.reserve(total);
    for (const auto& tree : trees) {
      const auto base = ops_.size();
      auto emit = [&](auto&& self, int node) -> Byte {
        if (node < 0) {
          return ~node;
        }
        const auto& [s, ids] = tree[node];
        const Byte left = self(self, s.left);
        const Byte right = self(self, s.right);
        const Byte index = indices.at({s.feature, ids.empty()});
        const auto& col = columns_[index];
        Bitmap bits{};
        auto set = [&](unsigned id) { bits[id / 8] |= 1u << (id % 8); };
        if (ids.empty()) {
          const auto& cuts = col.cuts;
          const auto end = std::lower_bound(cuts.begin(), cuts.end(),
                                            Cut{s.threshold, !s.strict});
          for (auto it = cuts.begin(); it <= end; ++it) {
            set(it - cuts.begin());
          }
          if (!s.nan_right) {
            set(col.extent - 1);
          }
        } else {
          for (auto id : ids) {
            set(id);
          }
          if (s.category_nan_left) {
            set(col.extent - 1);
          }
        }
        const unsigned bytes = wide_ ? (col.extent + 7) / 8 : 4;
        auto [it, fresh] = offsets.try_emplace({bytes, bits}, pool_.size());
        if (fresh) {
          if (pool_.size() + bytes > (1u << 24)) {
            throw std::length_error("Bitmap pool exceeds 24-bit offsets");
          }
          pool_.insert(pool_.end(), bits.begin(), bits.begin() + bytes);
        }
        const auto offset = it->second;
        ops_.push_back(
            {left, right, index, Byte(offset >> 16), std::uint16_t(offset)});
        return kLeaves + ops_.size() - base - 1;
      };
      if (!tree.empty()) {
        emit(emit, 0);
      }
    }
    if (wide_) {
      pool_.resize(pool_.size() + 63);
    }
    pool_.shrink_to_fit();
  }

  /// Owned buffer capacity, including cut tables, bitmap pool and guard,
  /// instructions, per-tree counts, padding and copied double leaf values.
  [[nodiscard]] std::size_t size_bytes() const noexcept {
    auto bytes = columns_.capacity() * sizeof(Column) + pool_.capacity() +
                 trees_.capacity() * sizeof(Tree) +
                 ops_.capacity() * sizeof(Op);
    for (const auto& col : columns_) {
      bytes += col.cuts.capacity() * sizeof(Cut);
    }
    return bytes;
  }

  /// Writes one raw double sum in tree order per row, zero for an empty
  /// forest. Reads exactly count * width row-major elements. Spans must not
  /// overlap and are not retained. Throws invalid_argument for missing
  /// features, incorrect input size or out.size() != count. No allocation.
  /// The wide AVX2 kernel uses about 96 KiB of stack for a 256-row block.
  void evaluate(std::span<const T> rows,
                std::size_t count,
                std::size_t width,
                std::span<double> out) const {
    evaluate_program(rows, count, width, out, {trees_, ops_.data()});
  }

 private:
  struct Program {
    std::span<const Tree> trees;
    const Op* ops;
  };

  void encode_row(std::span<const T> row, unsigned* ranks) const {
    for (std::size_t j = 0; j < columns_.size(); ++j) {
      const auto& col = columns_[j];
      ranks[j] = col.rank(row[col.source]);
    }
  }

  bool matches(const Op& op, unsigned rank) const {
    return rank < 512 && (pool_[op.offset() + rank / 8] & (1u << (rank % 8)));
  }

  unsigned select_scalar(const Op* ops,
                         unsigned count,
                         const unsigned* ranks) const {
    unsigned id = count ? kLeaves + count - 1 : 0;
    while (id >= kLeaves) {
      const auto& op = ops[id - kLeaves];
      id = matches(op, ranks[op.column]) ? op.left : op.right;
    }
    return id;
  }

  void evaluate_program(std::span<const T> rows,
                        std::size_t count,
                        std::size_t width,
                        std::span<double> out,
                        Program program) const {
    if (width < width_ || out.size() != count ||
        (count && width > rows.size() / count) ||
        rows.size() != count * width) {
      throw std::invalid_argument("Invalid bottom-up batch dimensions");
    }
    std::fill(out.begin(), out.end(), 0.0);
    if (program.trees.empty()) {
      return;
    }
    std::size_t pos = 0;
#if defined(__AVX512BW__)
    if (!wide_) {
      pos = vector_rows<false>(rows, width, out, program);
    }
#if defined(__AVX512VBMI__)
    else {
      pos = vector_rows<true>(rows, width, out, program);
    }
#elif defined(__AVX2__)
    else {
      pos = avx2_rows<true>(rows, width, out, program);
    }
#endif
#elif defined(__AVX2__)
    pos = wide_ ? avx2_rows<true>(rows, width, out, program)
                : avx2_rows<false>(rows, width, out, program);
#endif
    // Scalar traversal starts at the last instruction (the root).
    for (; pos < count; ++pos) {
      unsigned ranks[kColumns];
      encode_row(rows.subspan(pos * width, width), ranks);
      auto op = program.ops;
      for (const auto& tree : program.trees) {
        const unsigned id = select_scalar(op, tree.count, ranks);
        out[pos] += tree.values[id];
        op += tree.count;
      }
    }
  }

#if defined(__AVX2__) && (!defined(__AVX512BW__) || !defined(__AVX512VBMI__))
  static constexpr unsigned kMinRows256 = 8;

  template <bool Wide>
  struct Input256 {
    __m256i byte[Wide ? 4 : 1], bit;
  };

  // Four independent accumulators share each cut. Widening float to double
  // is exact and allows both input types to use 64-bit row strides.
  static __m256i ranks16(const Column& col, const T* x, std::size_t width) {
    const auto stride = _mm256_set_epi64x(3 * width, 2 * width, width, 0);
    __m256d samples[4];
    for (unsigned j = 0; j < 4; ++j) {
      const auto* base = x + 4 * j * width;
      if constexpr (sizeof(T) == 8) {
        samples[j] = _mm256_i64gather_pd(base, stride, 8);
      } else {
        samples[j] = _mm256_cvtps_pd(_mm256_i64gather_ps(base, stride, 4));
      }
    }
    __m128i r[4];
    if (col.cuts.empty()) {
      for (unsigned j = 0; j < 4; ++j) {
        const auto v = samples[j];
        const auto valid = _mm256_and_pd(
            _mm256_cmp_pd(v, _mm256_set1_pd(-1), _CMP_GT_OQ),
            _mm256_cmp_pd(v, _mm256_set1_pd(col.extent - col.nan_bin),
                          _CMP_LT_OQ));
        auto rank = _mm256_blendv_pd(_mm256_set1_pd(512), v, valid);
        if (col.nan_bin) {
          rank = _mm256_blendv_pd(rank, _mm256_set1_pd(col.extent - 1),
                                  _mm256_cmp_pd(v, v, _CMP_UNORD_Q));
        }
        r[j] = _mm256_cvttpd_epi32(rank);
      }
    } else {
      __m256i count[4]{};
      for (auto [threshold, inclusive] : col.cuts) {
        const auto cut = _mm256_set1_pd(threshold);
        for (unsigned j = 0; j < 4; ++j) {
          const auto crossed = inclusive
                                   ? _mm256_cmp_pd(samples[j], cut, _CMP_GT_OQ)
                                   : _mm256_cmp_pd(samples[j], cut, _CMP_GE_OQ);
          count[j] = _mm256_sub_epi64(count[j], _mm256_castpd_si256(crossed));
        }
      }
      for (unsigned j = 0; j < 4; ++j) {
        const auto nan = _mm256_cmp_pd(samples[j], samples[j], _CMP_UNORD_Q);
        const auto rank =
            _mm256_blendv_epi8(count[j], _mm256_set1_epi64x(col.extent - 1),
                               _mm256_castpd_si256(nan));
        r[j] = _mm256_castsi256_si128(_mm256_permutevar8x32_epi32(
            rank, _mm256_setr_epi32(0, 2, 4, 6, 0, 0, 0, 0)));
      }
    }
    return _mm256_set_m128i(_mm_packs_epi32(r[2], r[3]),
                            _mm_packs_epi32(r[0], r[1]));
  }

  template <bool Wide>
  static Input256<Wide> encode(const Column& col,
                               const T* x,
                               std::size_t width,
                               unsigned lanes) {
    __m256i a, b;
    if (lanes == 32 && col.cuts.size() <= 32) {
      a = ranks16(col, x, width);
      b = ranks16(col, x + 16 * width, width);
    } else {
      // Use binary search for large cut tables and never gather past a tail.
      alignas(32) std::uint16_t ranks[32]{};
      for (unsigned i = 0; i < lanes; ++i) {
        ranks[i] = col.rank(x[i * width]);
      }
      a = _mm256_load_si256(reinterpret_cast<const __m256i*>(ranks));
      b = _mm256_load_si256(reinterpret_cast<const __m256i*>(ranks + 16));
    }
    // Undo the lane-local packing order to keep leaf IDs in row order.
    auto pack = [](__m256i lo, __m256i hi) {
      return _mm256_permute4x64_epi64(_mm256_packus_epi16(lo, hi), 0xd8);
    };
    const auto index = pack(_mm256_srli_epi16(a, 3), _mm256_srli_epi16(b, 3));
    const auto mask = _mm256_set1_epi16(7);
    const auto shift =
        pack(_mm256_and_si256(a, mask), _mm256_and_si256(b, mask));
    const auto powers = _mm256_set1_epi64x(0x8040201008040201ULL);
    // Invalid categories have rank 512 (byte 64) and must never match.
    Input256<Wide> input;
    input.bit =
        _mm256_andnot_si256(_mm256_cmpeq_epi8(index, _mm256_set1_epi8(64)),
                            _mm256_shuffle_epi8(powers, shift));
    if constexpr (Wide) {
      // VPSHUFB zeroes bytes with the sign bit set. Enable just the
      // corresponding 16-byte quarter of the bitmap in each lane.
      const auto quarter = _mm256_and_si256(index, _mm256_set1_epi8(-16));
      for (unsigned q = 0; q < 4; ++q) {
        const auto active =
            _mm256_cmpeq_epi8(quarter, _mm256_set1_epi8(16 * q));
        input.byte[q] = _mm256_or_si256(
            index, _mm256_xor_si256(active, _mm256_set1_epi8(-1)));
      }
    } else {
      input.byte[0] = index;
    }
    return input;
  }

  template <bool Masked = false>
  static void add256(__m256i ids,
                     const double* values,
                     double* out,
                     std::uint32_t active = UINT32_MAX) {
    for (unsigned h = 0; h < 2; ++h) {
      auto part =
          h ? _mm256_extracti128_si256(ids, 1) : _mm256_castsi256_si128(ids);
      for (unsigned j = 0; j < 4; ++j) {
        const auto value =
            _mm256_i32gather_pd(values, _mm_cvtepu8_epi32(part), 8);
        const auto sum = _mm256_add_pd(_mm256_loadu_pd(out), value);
        if constexpr (Masked) {
          const auto mask = _mm256_sllv_epi64(
              _mm256_set1_epi64x(active), _mm256_set_epi64x(60, 61, 62, 63));
          _mm256_maskstore_pd(out, mask, sum);
          active >>= 4;
        } else {
          _mm256_storeu_pd(out, sum);
        }
        part = _mm_srli_si128(part, 4);
        out += 4;
      }
    }
  }

  template <bool Wide, unsigned groups>
  void select256(const Op* op,
                 unsigned count,
                 const Input256<Wide> (*input)[groups],
                 __m256i (*slots)[groups]) const {
    for (unsigned i = 0; i < count; ++i, ++op) {
      const auto* bits = pool_.data() + op->offset();
      __m256i bitmap[Wide ? 4 : 1];
      if constexpr (Wide) {
        for (unsigned q = 0; q < 4; ++q) {
          bitmap[q] = _mm256_broadcastsi128_si256(
              _mm_loadu_si128(reinterpret_cast<const __m128i*>(bits + 16 * q)));
        }
      } else {
        std::int32_t word;
        std::memcpy(&word, bits, sizeof(word));
        bitmap[0] = _mm256_set1_epi32(word);
      }
      for (unsigned g = 0; g < groups; ++g) {
        const auto& x = input[op->column][g];
        auto selected = _mm256_shuffle_epi8(bitmap[0], x.byte[0]);
        if constexpr (Wide) {
          const auto b = _mm256_shuffle_epi8(bitmap[1], x.byte[1]);
          const auto c = _mm256_shuffle_epi8(bitmap[2], x.byte[2]);
          const auto d = _mm256_shuffle_epi8(bitmap[3], x.byte[3]);
          selected = _mm256_or_si256(_mm256_or_si256(selected, b),
                                     _mm256_or_si256(c, d));
        }
        const auto right = _mm256_cmpeq_epi8(_mm256_and_si256(selected, x.bit),
                                             _mm256_setzero_si256());
        slots[kLeaves + i][g] =
            _mm256_blendv_epi8(slots[op->left][g], slots[op->right][g], right);
      }
    }
  }

  template <bool Wide, unsigned groups>
  std::size_t avx2_blocks(std::span<const T> rows,
                          std::size_t width,
                          std::span<double> out,
                          Program program) const {
    constexpr unsigned block = groups * 32;
    Input256<Wide> input[kColumns][groups];
    __m256i slots[2 * kLeaves - 1][groups];
    for (unsigned i = 0; i < kLeaves; ++i) {
      for (auto& slot : slots[i]) {
        slot = _mm256_set1_epi8(i);
      }
    }
    std::size_t pos = 0;
    for (; out.size() - pos >= (groups == 1 ? kMinRows256 : block);
         pos += block) {
      const unsigned lanes =
          groups == 1 ? std::min<std::size_t>(32, out.size() - pos) : 32;
      double tail[32];
      auto* destination = out.data() + pos;
      if (lanes < 32) {
        std::fill_n(tail, 32, 0.0);
        destination = tail;
      }
      for (std::size_t j = 0; j < columns_.size(); ++j) {
        const auto& col = columns_[j];
        for (unsigned g = 0; g < groups; ++g) {
          input[j][g] = encode<Wide>(
              col, rows.data() + (pos + 32 * g) * width + col.source, width,
              lanes);
        }
      }
      auto op = program.ops;
      for (const auto& tree : program.trees) {
        select256<Wide, groups>(op, tree.count, input, slots);
        op += tree.count;
        const unsigned root = tree.count ? kLeaves + tree.count - 1 : 0;
        for (unsigned g = 0; g < groups; ++g) {
          add256(slots[root][g], tree.values, destination + 32 * g);
        }
      }
      if (lanes < 32) {
        std::copy_n(tail, lanes, out.data() + pos);
        return out.size();
      }
    }
    return pos;
  }

  template <bool Wide>
  std::size_t avx2_rows(std::span<const T> rows,
                        std::size_t width,
                        std::span<double> out,
                        Program program) const {
    std::size_t pos = 0;
    if (out.size() >= 256) {
      pos = avx2_blocks<Wide, 8>(rows, width, out, program);
    }
    if (out.size() - pos >= 64) {
      pos += avx2_blocks<Wide, 2>(rows.subspan(pos * width), width,
                                  out.subspan(pos), program);
    }
    if (out.size() - pos >= kMinRows256) {
      pos += avx2_blocks<Wide, 1>(rows.subspan(pos * width), width,
                                  out.subspan(pos), program);
    }
    return pos;
  }
#endif

#if defined(__AVX512BW__)
  // Count crossed boundaries across a full sample group. Each threshold is
  // shared by eight independent vectors, avoiding per-row binary searches.
  static void numerical_group(const Column& col,
                              const T* x,
                              std::size_t width,
                              Byte* byte,
                              Byte* bit) {
    const auto stride =
        _mm512_set_epi64(7 * width, 6 * width, 5 * width, 4 * width, 3 * width,
                         2 * width, width, 0);
    __m512d samples[8];
    __m512i ranks[8];
    for (unsigned j = 0; j < 8; ++j) {
      const T* base = x + 8 * j * width;
      if constexpr (sizeof(T) == 8) {
        samples[j] = _mm512_i64gather_pd(stride, base, 8);
      } else {
        samples[j] = _mm512_cvtps_pd(_mm512_i64gather_ps(stride, base, 4));
      }
      ranks[j] = _mm512_setzero_si512();
    }
    for (auto [threshold, inclusive] : col.cuts) {
      auto cut = _mm512_set1_pd(threshold);
      for (unsigned j = 0; j < 8; ++j) {
        auto crossed = inclusive
                           ? _mm512_cmp_pd_mask(samples[j], cut, _CMP_GT_OQ)
                           : _mm512_cmp_pd_mask(samples[j], cut, _CMP_GE_OQ);
        ranks[j] = _mm512_mask_add_epi64(ranks[j], crossed, ranks[j],
                                         _mm512_set1_epi64(1));
      }
    }
    for (unsigned j = 0; j < 8; ++j) {
      auto nan = _mm512_cmp_pd_mask(samples[j], samples[j], _CMP_UNORD_Q);
      auto rank = _mm512_mask_set1_epi64(ranks[j], nan, col.extent - 1);
      auto one_hot = _mm512_sllv_epi64(
          _mm512_set1_epi64(1), _mm512_and_si512(rank, _mm512_set1_epi64(7)));
      _mm_storel_epi64(reinterpret_cast<__m128i*>(byte + 8 * j),
                       _mm512_cvtepi64_epi8(_mm512_srli_epi64(rank, 3)));
      _mm_storel_epi64(reinterpret_cast<__m128i*>(bit + 8 * j),
                       _mm512_cvtepi64_epi8(one_hot));
    }
  }

  // Two 16-way permutations, selected by bit 4 of each leaf ID.
  template <int I, bool Masked = false>
  static void add(__m512i ids,
                  const __m512d* values,
                  double* out,
                  std::uint64_t active = UINT64_MAX) {
    const auto part = _mm512_extracti32x4_epi32(ids, I / 2);
    const auto ix = _mm512_cvtepu8_epi64(_mm_srli_si128(part, 8 * (I % 2)));
    const auto lo = _mm512_permutex2var_pd(values[0], ix, values[1]);
    const auto hi = _mm512_permutex2var_pd(values[2], ix, values[3]);
    const auto mask = _mm512_test_epi64_mask(ix, _mm512_set1_epi64(16));
    const auto value = _mm512_mask_blend_pd(mask, lo, hi);
    const auto sum = _mm512_add_pd(_mm512_loadu_pd(out + 8 * I), value);
    if constexpr (Masked) {
      _mm512_mask_storeu_pd(out + 8 * I, active >> (8 * I), sum);
    } else {
      _mm512_storeu_pd(out + 8 * I, sum);
    }
    if constexpr (I < 7) {
      add<I + 1, Masked>(ids, values, out, active);
    }
  }

  template <bool Wide>
  std::size_t vector_rows(std::span<const T> rows,
                          std::size_t width,
                          std::span<double> out,
                          Program program) const {
    std::size_t pos = 0;
    if (out.size() >= 256) {
      pos = blocks<Wide, 4>(rows, width, out, program);
    }
    if (out.size() - pos >= 128) {
      pos += blocks<Wide, 2>(rows.subspan(pos * width), width, out.subspan(pos),
                             program);
    }
    if (out.size() - pos >= 16) {
      pos += blocks<Wide, 1>(rows.subspan(pos * width), width, out.subspan(pos),
                             program);
    }
    return pos;
  }

  struct Input {
    __m512i byte, bit;
  };

  static Input encode512(const Column& col,
                         const T* x,
                         std::size_t width,
                         unsigned lanes) {
    alignas(64) Byte byte[64], bit[64];
    if (lanes == 64 && !col.cuts.empty() && col.cuts.size() <= 32) {
      numerical_group(col, x, width, byte, bit);
    } else {
      if (lanes < 64) {
        // Unused lanes always take the right branch and never reach out.
        std::fill_n(byte, 64, 0);
        std::fill_n(bit, 64, 0);
      }
      for (unsigned i = 0; i < lanes; ++i) {
        const auto rank = col.rank(x[i * width]);
        byte[i] = rank / 8;
        bit[i] = rank < 512 ? 1u << (rank % 8) : 0;
      }
    }
    return {_mm512_load_si512(byte), _mm512_load_si512(bit)};
  }

  template <bool Wide, unsigned groups>
  void select512(const Op* op,
                 unsigned count,
                 const Input (*input)[groups],
                 __m512i (*slots)[groups]) const {
    for (unsigned i = 0; i < count; ++i, ++op) {
      const auto* bits = pool_.data() + op->offset();
      __m512i bitmap;
      if constexpr (Wide) {
        bitmap = _mm512_loadu_si512(bits);
      } else {
        std::int32_t word;
        std::memcpy(&word, bits, sizeof(word));
        bitmap = _mm512_set1_epi32(word);
      }
      for (unsigned g = 0; g < groups; ++g) {
        const auto& x = input[op->column][g];
#if defined(__AVX512VBMI__)
        const auto selected = Wide ? _mm512_permutexvar_epi8(x.byte, bitmap)
                                   : _mm512_shuffle_epi8(bitmap, x.byte);
#else
        static_assert(!Wide);
        const auto selected = _mm512_shuffle_epi8(bitmap, x.byte);
#endif
        const auto mask = _mm512_test_epi8_mask(selected, x.bit);
        slots[kLeaves + i][g] = _mm512_mask_blend_epi8(
            mask, slots[op->right][g], slots[op->left][g]);
      }
    }
  }

  template <bool Wide, unsigned groups>
  std::size_t blocks(std::span<const T> rows,
                     std::size_t width,
                     std::span<double> out,
                     Program program) const {
    constexpr unsigned block = groups * 64;
    Input input[kColumns][groups];
    __m512i slots[2 * kLeaves - 1][groups];
    for (unsigned i = 0; i < kLeaves; ++i) {
      for (auto& slot : slots[i]) {
        slot = _mm512_set1_epi8(i);
      }
    }
    std::size_t pos = 0;
    for (; out.size() - pos >= (groups == 1 ? 16 : block); pos += block) {
      const auto lanes =
          groups == 1 ? std::min<std::size_t>(64, out.size() - pos) : 64;
      double tail[64];
      auto* destination = out.data() + pos;
      if (lanes < 64) {
        std::fill_n(tail, 64, 0.0);
        destination = tail;
      }
      for (std::size_t j = 0; j < columns_.size(); ++j) {
        const auto& col = columns_[j];
        for (unsigned g = 0; g < groups; ++g) {
          input[j][g] =
              encode512(col, rows.data() + (pos + 64 * g) * width + col.source,
                        width, lanes);
        }
      }
      auto op = program.ops;
      for (const auto& tree : program.trees) {
        select512<Wide, groups>(op, tree.count, input, slots);
        op += tree.count;
        const unsigned root = tree.count ? kLeaves + tree.count - 1 : 0;
        const __m512d values[] = {_mm512_loadu_pd(tree.values),
                                  _mm512_loadu_pd(tree.values + 8),
                                  _mm512_loadu_pd(tree.values + 16),
                                  _mm512_loadu_pd(tree.values + 24)};
        for (unsigned g = 0; g < groups; ++g) {
          add<0>(slots[root][g], values, destination + 64 * g);
        }
      }
      if (lanes < 64) {
        std::copy_n(tail, lanes, out.data() + pos);
        return out.size();
      }
    }
    return pos;
  }
#endif
};
}  // namespace pixie::decision_tree
