#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#if defined(__SSE2__)
#include <immintrin.h>
#elif defined(__aarch64__) && defined(__ARM_NEON)
#include <arm_neon.h>
#endif

#include "pixie/decision_tree.h"
#include "pixie/decision_tree/detail/cohort.h"
#include "pixie/decision_tree/detail/compensation.h"
#include "pixie/decision_tree/detail/hybrid_search.h"

namespace pixie::decision_tree {

/// One numerical predicate shared by every node at a depth. Comparison
/// specifies the left branch. NaNs follow missing independently of the cut.
template <class T>
struct ObliviousLevel {
  std::uint32_t feature;
  T threshold;
  Comparison comparison = Comparison::LessEqual;
  MissingDirection missing = MissingDirection::Left;
};

/// Borrowed tree with 2^depth leaves. A right turn at level i sets bit i
/// of the leaf index, starting with bit zero at the root. No levels means
/// one constant leaf. Leaves are row-major [2^depth, D], where D is the
/// forest's output count. Keep both spans valid through construction.
template <class T>
struct ObliviousTree {
  std::span<const ObliviousLevel<T>> levels;
  std::span<const double> leaves;
  double weight = 1;
};

/// Immutable symmetric forest. Every tree contributes to all outputs.
template <class T>
class ObliviousForest final : public DecisionForestBase<ObliviousForest<T>, T> {
  static_assert(std::is_same_v<T, float> || std::is_same_v<T, double>);
  friend class DecisionForestBase<ObliviousForest, T>;

 public:
  /// Copies the descriptors' contents and folds tree weights into leaves.
  /// Predict returns bias + scale * sum. Throws invalid_argument for invalid
  /// feature IDs, nonnumeric predicates, NaN thresholds or wrong leaf counts.
  /// Fast float prediction uses SIMD for up to eight levels and 32 input
  /// features when all tests are inclusive with missing values going left.
  /// Larger batches can also use exact byte ranks for float or double,
  /// including strict comparisons and both missing directions. The rank
  /// index is optional and does not restrict which models can be loaded.
  explicit ObliviousForest(std::span<const ObliviousTree<T>> trees,
                           double bias = 0,
                           double scale = 1)
      : ObliviousForest(trees, {&bias, 1}, scale, true) {}

  /// Copies trees and bias. Each leaf must have D = bias.size() values.
  /// Throws invalid_argument for D = 0, size overflow or invalid trees as
  /// above. When fuse_weights is false, per-tree predictions retain the
  /// original leaf values and only aggregate predictions apply weights.
  ObliviousForest(std::span<const ObliviousTree<T>> trees,
                  std::span<const double> bias,
                  double scale,
                  bool fuse_weights)
      : bias_(bias.begin(), bias.end()), scale_(scale), fused_(fuse_weights) {
    if (bias.empty() || trees.size() > SIZE_MAX / bias.size()) {
      throw std::invalid_argument("Invalid oblivious output dimensions");
    }
    offsets_.reserve(trees.size() + 1);
    offsets_.push_back(0);
    outputs_.resize(trees.size());
    weights_.reserve(trees.size());
    trees_.reserve(trees.size());
    for (const auto& tree : trees) {
      const auto depth = tree.levels.size();
      if (depth >= std::numeric_limits<std::size_t>::digits ||
          bias.size() > (SIZE_MAX >> depth) ||
          tree.leaves.size() != (bias.size() << depth)) {
        throw std::invalid_argument("Expected 2^depth oblivious leaves");
      }
      offsets_.push_back(offsets_.back() + bias.size());
      weights_.push_back(fused_ ? 1 : tree.weight);
      trees_.push_back({levels_.size(), depth, values_.size()});
      for (const auto& level : tree.levels) {
        if (level.feature == UINT32_MAX || std::isnan(level.threshold) ||
            level.comparison > Comparison::LessEqual ||
            level.missing > MissingDirection::Right) {
          throw std::invalid_argument("Invalid numerical oblivious split");
        }
        width_ = std::max(width_, std::size_t(level.feature) + 1);
        levels_.push_back(level);
      }
      for (double value : tree.leaves) {
        values_.push_back(fused_ ? tree.weight * value : value);
      }
    }
    // SIMD reductions gather one scalar per leaf without a weight multiply.
    if (bias.size() != 1 || !std::all_of(weights_.begin(), weights_.end(),
                                         [](double w) { return w == 1; })) {
      return;
    }
#if defined(__SSE2__) || (defined(__aarch64__) && defined(__ARM_NEON))
    if constexpr (std::is_same_v<T, float>) {
      if (width_ && width_ <= 32 &&
          std::all_of(trees_.begin(), trees_.end(),
                      [](const auto& t) { return t.depth <= 8; }) &&
          std::all_of(levels_.begin(), levels_.end(), [](const auto& l) {
            return l.comparison == Comparison::LessEqual &&
                   l.missing == MissingDirection::Left;
          })) {
        blocks_.resize((trees.size() + kPack - 1) / kPack);
        for (std::size_t t = 0; t < trees.size(); ++t) {
          max_depth_ = std::max(max_depth_, trees[t].levels.size());
          auto& block = blocks_[t / kPack];
          // Padded comparisons never set a bit, even for +infinity and NaN.
          if (!(t % kPack)) {
            block.cut.fill(std::numeric_limits<float>::infinity());
          }
          for (std::size_t i = 0; i < trees[t].levels.size(); ++i) {
            block.feature[(t % kPack) * 8 + i] = trees[t].levels[i].feature;
            block.cut[(t % kPack) * 8 + i] = trees[t].levels[i].threshold;
          }
        }
      }
    }
#endif
#if (defined(__AVX512F__) && defined(__AVX512BW__)) || defined(__AVX2__) || \
    (defined(__aarch64__) && defined(__ARM_NEON))
    // Encoding must amortize against the existing direct float kernel.
    // AVX2 favors direct comparisons even on the larger float models.
#if (defined(__AVX512F__) && defined(__AVX512BW__)) || \
    (defined(__aarch64__) && defined(__ARM_NEON))
    constexpr bool byte_preferred = true;
#else
    constexpr bool byte_preferred = false;
#endif
    if (!blocks_.empty() &&
        (!byte_preferred || trees.size() < 256 || max_depth_ < 5)) {
      return;
    }
    if (trees.size() >= 32 && width_ && width_ <= 128 &&
        std::all_of(trees_.begin(), trees_.end(),
                    [](const auto& tree) { return tree.depth <= 8; })) {
      compile_bins();
    }
#endif
  }

  /// Calls callback once with source-order tree views valid only during the
  /// call. Fused trees expose weighted leaves and unit weights.
  template <class Callback>
  decltype(auto) with_trees(Callback&& callback) const {
    std::vector<ObliviousTree<T>> views;
    views.reserve(trees_.size());
    for (std::size_t t = 0; t < trees_.size(); ++t) {
      const auto& tree = trees_[t];
      views.push_back(
          {std::span(levels_).subspan(tree.start, tree.depth),
           std::span(values_).subspan(tree.base, bias_.size() << tree.depth),
           weights_[t]});
    }
    return std::forward<Callback>(callback)(
        std::span<const ObliviousTree<T>>(views));
  }

 private:
  struct Program {
    std::size_t start, depth, base;
  };
  std::vector<Program> trees_;
  std::vector<ObliviousLevel<T>> levels_;
  std::vector<double> values_;
#if defined(__AVX512F__)
  static constexpr unsigned kPack = 2;
  using Feature = std::uint8_t;
#elif defined(__aarch64__) && defined(__ARM_NEON)
  static constexpr unsigned kPack = 1;
  using Feature = std::uint8_t;
#else
  static constexpr unsigned kPack = 1;
  using Feature = int;
#endif
  struct Block {
    std::array<Feature, 8 * kPack> feature{};
    std::array<float, 8 * kPack> cut;
  };
  std::vector<Block> blocks_;
  struct Column : detail::cohort::Column<T> {
    bool nan_right;
#if (defined(__AVX512F__) && defined(__AVX512BW__)) || \
    (defined(__aarch64__) && defined(__ARM_NEON))
    detail::HybridSearch<T> search;
#endif
  };
  struct ByteTree {
    std::uint8_t feature[8]{}, cut[8]{};
  };
  std::vector<Column> columns_;
  std::vector<ByteTree> codes_;

  // Give opposite NaN directions separate columns. A NaN then ranks
  // below every cut (0) or above every cut (255), so one unsigned
  // comparison also handles missing values. Padding never beats 255.
  void compile_bins() {
    std::vector<Column> cols;
    std::array<int, 256> index{};
    index.fill(-1);
    auto slot = [&](const auto& l) -> int& {
      return index[2 * l.feature + (l.missing == MissingDirection::Right)];
    };
    for (const auto& l : levels_) {
      auto& f = slot(l);
      if (f < 0) {
        f = cols.size();
        cols.emplace_back();
        cols.back().source = l.feature;
        cols.back().nan_right = l.missing == MissingDirection::Right;
      }
      cols[f].cuts.emplace_back(l.threshold,
                                l.comparison == Comparison::LessEqual);
    }
    for (auto& col : cols) {
      col.prepare();
      if (col.cuts.size() > 254) {
        return;
      }
    }
    columns_ = std::move(cols);
    codes_.resize(trees_.size());
    for (std::size_t t = 0; t < trees_.size(); ++t) {
      auto& b = codes_[t];
      std::fill_n(b.cut, 8, 255);
      max_depth_ = std::max(max_depth_, trees_[t].depth);
      for (unsigned i = 0; i < trees_[t].depth; ++i) {
        const auto& l = levels_[trees_[t].start + i];
        b.feature[i] = slot(l);
        const auto& cuts = columns_[b.feature[i]].cuts;
        b.cut[i] =
            std::lower_bound(
                cuts.begin(), cuts.end(),
                typename Column::Cut{l.threshold,
                                     l.comparison == Comparison::LessEqual}) -
            cuts.begin();
      }
    }
#if (defined(__AVX512F__) && defined(__AVX512BW__)) || \
    (defined(__aarch64__) && defined(__ARM_NEON))
    for (auto& column : columns_) {
      column.search.prepare(column);
      std::vector<typename Column::Cut>().swap(column.cuts);
    }
#endif
  }
#if defined(__AVX512F__) && defined(__AVX512BW__)
  template <unsigned Depth>
  void reduce_bins(const std::uint8_t (*bins)[64],
                   double* out,
                   std::size_t limit) const {
    __m512d sum[8]{};
    auto select = [&](const ByteTree& b) {
      auto ids = _mm512_setzero_si512();
      for (unsigned i = 0; i < Depth; ++i) {
        auto col = _mm512_load_si512(bins[b.feature[i]]);
        auto mask = _mm512_cmpgt_epu8_mask(col, _mm512_set1_epi8(b.cut[i]));
        ids = _mm512_mask_add_epi8(ids, mask, ids, _mm512_set1_epi8(1 << i));
      }
      return ids;
    };
    for (std::size_t t = 0; t < limit; ++t) {
      alignas(64) std::uint8_t idx[64];
      _mm512_store_si512(idx, select(codes_[t]));
      for (unsigned g = 0; g < 8; ++g) {
        auto id = _mm256_cvtepu8_epi32(
            _mm_loadl_epi64(reinterpret_cast<const __m128i*>(idx + 8 * g)));
        sum[g] = _mm512_add_pd(sum[g], _mm512_mask_i32gather_pd(
                                           _mm512_setzero_pd(), 255, id,
                                           values_.data() + trees_[t].base, 8));
      }
    }
    for (unsigned g = 0; g < 8; ++g) {
      _mm512_storeu_pd(out + 8 * g, sum[g]);
    }
  }
#elif defined(__aarch64__) && defined(__ARM_NEON)
  template <unsigned Depth>
  void reduce_bins(const std::uint8_t (*bins)[64],
                   double* out,
                   std::size_t limit,
                   unsigned count = 64) const {
    auto acc8 = [](const double* y, std::uint64_t w, float64x2_t* dst) {
      dst[0] = vaddq_f64(dst[0], float64x2_t{y[w & 0xff], y[(w >> 8) & 0xff]});
      dst[1] = vaddq_f64(dst[1],
                         float64x2_t{y[(w >> 16) & 0xff], y[(w >> 24) & 0xff]});
      dst[2] = vaddq_f64(dst[2],
                         float64x2_t{y[(w >> 32) & 0xff], y[(w >> 40) & 0xff]});
      dst[3] = vaddq_f64(dst[3],
                         float64x2_t{y[(w >> 48) & 0xff], y[(w >> 56) & 0xff]});
    };
    unsigned start = 0;
    for (; start + 32 <= count; start += 32) {
      float64x2_t sum[16]{};
      for (std::size_t t = 0; t < limit; ++t) {
        const auto& b = codes_[t];
        uint8x16_t id0 = vdupq_n_u8(0), id1 = vdupq_n_u8(0);
        for (unsigned i = 0; i < Depth; ++i) {
          const uint8x16_t c0 = vld1q_u8(bins[b.feature[i]] + start);
          const uint8x16_t c1 = vld1q_u8(bins[b.feature[i]] + start + 16);
          const uint8x16_t cut = vdupq_n_u8(b.cut[i]);
          const uint8x16_t bit = vdupq_n_u8(static_cast<std::uint8_t>(1u << i));
          id0 = vorrq_u8(id0, vandq_u8(vcgtq_u8(c0, cut), bit));
          id1 = vorrq_u8(id1, vandq_u8(vcgtq_u8(c1, cut), bit));
        }
        const double* y = values_.data() + trees_[t].base;
        acc8(y, vgetq_lane_u64(vreinterpretq_u64_u8(id0), 0), sum);
        acc8(y, vgetq_lane_u64(vreinterpretq_u64_u8(id0), 1), sum + 4);
        acc8(y, vgetq_lane_u64(vreinterpretq_u64_u8(id1), 0), sum + 8);
        acc8(y, vgetq_lane_u64(vreinterpretq_u64_u8(id1), 1), sum + 12);
      }
      for (unsigned g = 0; g < 16; ++g) {
        vst1q_f64(out + start + 2 * g, sum[g]);
      }
    }
    if (start < count) {
      float64x2_t sum[8]{};
      for (std::size_t t = 0; t < limit; ++t) {
        const auto& b = codes_[t];
        uint8x16_t id0 = vdupq_n_u8(0);
        for (unsigned i = 0; i < Depth; ++i) {
          const uint8x16_t c0 = vld1q_u8(bins[b.feature[i]] + start);
          const uint8x16_t cut = vdupq_n_u8(b.cut[i]);
          const uint8x16_t bit = vdupq_n_u8(static_cast<std::uint8_t>(1u << i));
          id0 = vorrq_u8(id0, vandq_u8(vcgtq_u8(c0, cut), bit));
        }
        const double* y = values_.data() + trees_[t].base;
        acc8(y, vgetq_lane_u64(vreinterpretq_u64_u8(id0), 0), sum);
        acc8(y, vgetq_lane_u64(vreinterpretq_u64_u8(id0), 1), sum + 4);
      }
      for (unsigned g = 0; g < 8; ++g) {
        vst1q_f64(out + start + 2 * g, sum[g]);
      }
    }
  }
#elif defined(__AVX2__)
  // Search all rows at the same step size so the compiler can vectorize
  // the probes. A strict cut is crossed at equality, an inclusive one above.
  static void encode_avx2(const Column& col,
                          const T* input,
                          std::size_t width,
                          std::uint8_t* dst) {
    using Key = std::conditional_t<std::is_same_v<T, float>, std::int32_t,
                                   std::int64_t>;
    auto rank = [](T x) {
      const auto bits = std::bit_cast<Key>(x);
      return bits < 0 ? std::numeric_limits<Key>::min() - bits : bits;
    };
    Key keys[254], values[64];
    unsigned count[64]{};
    for (unsigned j = 0; j < col.cuts.size(); ++j) {
      auto [cut, inclusive] = col.cuts[j];
      keys[j] = rank(cut) + inclusive;
    }
    for (unsigned i = 0; i < 64; ++i) {
      values[i] = rank(input[i * width]);
    }
    for (unsigned n = col.cuts.size(); n; n /= 2) {
      const unsigned step = (n + 1) / 2;
      for (unsigned i = 0; i < 64; ++i) {
        count[i] += step * (values[i] >= keys[count[i] + step - 1]);
      }
    }
    constexpr auto inf = std::bit_cast<Key>(std::numeric_limits<T>::infinity());
    for (unsigned i = 0; i < 64; ++i) {
      dst[i] = values[i] < -inf || values[i] > inf ? 255 : count[i];
    }
  }
  template <unsigned Depth>
  void reduce_bins(const std::uint8_t (*bins)[64],
                   double* out,
                   std::size_t limit) const {
    for (unsigned start : {0u, 32u}) {
      __m256d sum[8]{};
      for (std::size_t t = 0; t < limit; ++t) {
        const auto& b = codes_[t];
        auto ids = _mm256_setzero_si256();
        for (unsigned i = 0; i < Depth; ++i) {
          auto col = _mm256_load_si256(
              reinterpret_cast<const __m256i*>(bins[b.feature[i]] + start));
          auto mask = _mm256_cmpgt_epi8(col, _mm256_set1_epi8(b.cut[i] ^ 128));
          ids = _mm256_or_si256(
              ids, _mm256_and_si256(mask, _mm256_set1_epi8(1 << i)));
        }
        alignas(32) std::uint8_t idx[32];
        _mm256_store_si256(reinterpret_cast<__m256i*>(idx), ids);
        for (unsigned g = 0; g < 8; ++g) {
          auto id = _mm_cvtepu8_epi32(_mm_loadu_si32(idx + 4 * g));
          sum[g] = _mm256_add_pd(
              sum[g],
              _mm256_i32gather_pd(values_.data() + trees_[t].base, id, 8));
        }
      }
      for (unsigned g = 0; g < 8; ++g) {
        _mm256_storeu_pd(out + start + 4 * g, sum[g]);
      }
    }
  }
#endif
#if (defined(__AVX512F__) && defined(__AVX512BW__)) || defined(__AVX2__) || \
    (defined(__aarch64__) && defined(__ARM_NEON))
  template <unsigned Depth>
  void quantized(const T* x,
                 std::size_t width,
                 double* out,
                 std::size_t limit,
                 unsigned count = 64) const {
    alignas(64) std::uint8_t bins[256][64];
    for (unsigned f = 0; f < columns_.size(); ++f) {
      const auto& column = columns_[f];
      const auto* source = x + column.source;
#if (defined(__AVX512F__) && defined(__AVX512BW__)) || \
    (defined(__aarch64__) && defined(__ARM_NEON))
      column.search.encode_n(source, width, bins[f], count);
#else
      (void)count;
      encode_avx2(column, source, width, bins[f]);
#endif
      if (!columns_[f].nan_right) {
        for (unsigned i = 0; i < count; ++i) {
          if (bins[f][i] == 255) {
            bins[f][i] = 0;
          }
        }
      }
#if defined(__AVX2__) && (!defined(__AVX512F__) || !defined(__AVX512BW__))
      // Flip the sign bit on both operands for signed AVX2 byte compares.
      for (auto& v : bins[f]) {
        v ^= 128;
      }
#endif
    }
#if defined(__aarch64__) && defined(__ARM_NEON)
    reduce_bins<Depth>(bins, out, limit, count);
#else
    reduce_bins<Depth>(bins, out, limit);
#endif
    if (bias_[0] != 0 || scale_ != 1) {
      for (unsigned i = 0; i < count; ++i) {
        out[i] = bias_[0] + scale_ * out[i];
      }
    }
  }
#endif
  std::size_t max_depth_ = 0;
  std::size_t width_ = 0;
  std::vector<std::size_t> offsets_, outputs_;
  std::vector<double> weights_, bias_;
  double scale_;
  bool fused_;

  std::size_t feature_count_impl() const noexcept { return width_; }
  std::size_t output_count_impl() const noexcept { return bias_.size(); }
  std::size_t tree_count_impl() const noexcept { return trees_.size(); }
  std::size_t leaf_count_impl() const noexcept {
    return values_.size() / bias_.size();
  }
  std::span<const std::size_t> tree_output_offsets_impl() const noexcept {
    return offsets_;
  }
  std::span<const std::size_t> tree_outputs_impl() const noexcept {
    return outputs_;
  }
  std::span<const double> weights_impl() const noexcept { return weights_; }
  std::span<const double> bias_impl() const noexcept { return bias_; }
  double scale_impl() const noexcept { return scale_; }
  bool fuse_weights_impl() const noexcept { return fused_; }
  std::size_t size_bytes_impl() const noexcept {
    auto bytes = columns_.capacity() * sizeof(Column) +
                 codes_.capacity() * sizeof(ByteTree);
    for (const auto& col : columns_) {
      bytes += col.cuts.capacity() * sizeof(typename Column::Cut);
#if (defined(__AVX512F__) && defined(__AVX512BW__)) || \
    (defined(__aarch64__) && defined(__ARM_NEON))
      bytes += col.search.size_bytes();
#endif
    }
    return bytes + trees_.capacity() * sizeof(Program) +
           levels_.capacity() * sizeof(ObliviousLevel<T>) +
           blocks_.capacity() * sizeof(Block) +
           (offsets_.capacity() + outputs_.capacity()) * sizeof(std::size_t) +
           (values_.capacity() + weights_.capacity() + bias_.capacity()) *
               sizeof(double);
  }

#if defined(__aarch64__) && defined(__ARM_NEON)
  double single(const float* row, std::size_t limit) const {
    alignas(64) float buf[32]{};
    std::memcpy(buf, row, width_ * sizeof(float));
    const auto* bytes = reinterpret_cast<const std::uint8_t*>(buf);
    const uint8x16x4_t bank0 = vld1q_u8_x4(bytes);
    uint8x16x4_t bank1;
    if (width_ > 16) {
      bank1 = vld1q_u8_x4(bytes + 64);
    }
    const uint32x4_t base_bytes = vdupq_n_u32(0x03020100u);
    const uint8x16_t c64 = vdupq_n_u8(64);
    static constexpr std::uint8_t kBits[8] = {1, 2, 4, 8, 16, 32, 64, 128};
    const uint8x8_t weights = vld1_u8(kBits);

    auto eval_tree = [&](const Block& b) -> unsigned {
      const uint16x8_t f16 = vmovl_u8(vld1_u8(b.feature.data()));
      const uint32x4_t flo = vmovl_u16(vget_low_u16(f16));
      const uint32x4_t fhi = vmovl_u16(vget_high_u16(f16));
      const uint8x16_t blo =
          vreinterpretq_u8_u32(vmlaq_n_u32(base_bytes, flo, 0x04040404u));
      const uint8x16_t bhi =
          vreinterpretq_u8_u32(vmlaq_n_u32(base_bytes, fhi, 0x04040404u));
      uint8x16_t dlo = vqtbl4q_u8(bank0, blo);
      uint8x16_t dhi = vqtbl4q_u8(bank0, bhi);
      if (width_ > 16) {
        dlo = vqtbx4q_u8(dlo, bank1, veorq_u8(blo, c64));
        dhi = vqtbx4q_u8(dhi, bank1, veorq_u8(bhi, c64));
      }
      const uint32x4_t mlo =
          vcgtq_f32(vreinterpretq_f32_u8(dlo), vld1q_f32(b.cut.data()));
      const uint32x4_t mhi =
          vcgtq_f32(vreinterpretq_f32_u8(dhi), vld1q_f32(b.cut.data() + 4));
      const uint16x8_t m16 = vcombine_u16(vmovn_u32(mlo), vmovn_u32(mhi));
      return vaddv_u8(vand_u8(vmovn_u16(m16), weights));
    };

    double sum = 0;
    std::size_t t = 0;
    for (; t + 1 < limit; t += 2) {
      const unsigned id0 = eval_tree(blocks_[t]);
      const unsigned id1 = eval_tree(blocks_[t + 1]);
      sum += values_[trees_[t].base + id0];
      sum += values_[trees_[t + 1].base + id1];
    }
    if (t < limit) {
      sum += values_[trees_[t].base + eval_tree(blocks_[t])];
    }
    return bias_[0] + scale_ * sum;
  }

  template <unsigned Depth>
  void batch(const float* input,
             std::size_t width,
             double* out,
             std::size_t limit) const {
    alignas(64) float columns[32][16];
    for (std::size_t c = 0; c < width_; ++c) {
      for (unsigned r = 0; r < 16; ++r) {
        columns[c][r] = input[r * width + c];
      }
    }
    float64x2_t sum[8]{};
    for (std::size_t t = 0; t < limit; ++t) {
      const auto& block = blocks_[t];
      uint32x4_t id0 = vdupq_n_u32(0), id1 = vdupq_n_u32(0);
      uint32x4_t id2 = vdupq_n_u32(0), id3 = vdupq_n_u32(0);
      for (unsigned i = 0; i < Depth; ++i) {
        const float* col = columns[block.feature[i]];
        const float32x4_t cut = vdupq_n_f32(block.cut[i]);
        const uint32x4_t bit = vdupq_n_u32(1u << i);
        id0 = vorrq_u32(id0, vandq_u32(vcgtq_f32(vld1q_f32(col), cut), bit));
        id1 =
            vorrq_u32(id1, vandq_u32(vcgtq_f32(vld1q_f32(col + 4), cut), bit));
        id2 =
            vorrq_u32(id2, vandq_u32(vcgtq_f32(vld1q_f32(col + 8), cut), bit));
        id3 =
            vorrq_u32(id3, vandq_u32(vcgtq_f32(vld1q_f32(col + 12), cut), bit));
      }
      const double* y = values_.data() + trees_[t].base;
      auto acc4 = [&](uint32x4_t id, float64x2_t* dst) {
        dst[0] = vaddq_f64(dst[0], float64x2_t{y[vgetq_lane_u32(id, 0)],
                                               y[vgetq_lane_u32(id, 1)]});
        dst[1] = vaddq_f64(dst[1], float64x2_t{y[vgetq_lane_u32(id, 2)],
                                               y[vgetq_lane_u32(id, 3)]});
      };
      acc4(id0, sum);
      acc4(id1, sum + 2);
      acc4(id2, sum + 4);
      acc4(id3, sum + 6);
    }
    for (unsigned g = 0; g < 8; ++g) {
      vst1q_f64(out + 2 * g, sum[g]);
    }
    if (bias_[0] != 0 || scale_ != 1) {
      for (unsigned r = 0; r < 16; ++r) {
        out[r] = bias_[0] + scale_ * out[r];
      }
    }
  }
#elif defined(__SSE2__)
  double single(const float* row, std::size_t limit) const {
    double sum = 0;
#if defined(__AVX512F__)
    // Both banks together cover every feature, including short final rows.
    const auto lo = _mm512_maskz_loadu_ps(
        static_cast<__mmask16>((1ull << width_) - 1), row);
    const auto hi =
        width_ > 16 ? _mm512_maskz_loadu_ps((1u << (width_ - 16)) - 1, row + 16)
                    : _mm512_setzero_ps();
#elif defined(__AVX2__)
    const auto lanes = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
    const auto lo = _mm256_maskload_ps(
        row, _mm256_cmpgt_epi32(_mm256_set1_epi32(width_), lanes));
    const auto hi =
        width_ > 8 ? _mm256_maskload_ps(
                         row + 8, _mm256_cmpgt_epi32(
                                      _mm256_set1_epi32(width_ - 8), lanes))
                   : _mm256_setzero_ps();
    const auto third =
        width_ > 16 ? _mm256_maskload_ps(
                          row + 16, _mm256_cmpgt_epi32(
                                        _mm256_set1_epi32(width_ - 16), lanes))
                    : _mm256_setzero_ps();
    const auto fourth =
        width_ > 24 ? _mm256_maskload_ps(
                          row + 24, _mm256_cmpgt_epi32(
                                        _mm256_set1_epi32(width_ - 24), lanes))
                    : _mm256_setzero_ps();
#endif
    std::size_t t = 0;
#if defined(__AVX512F__)
    for (; t + 1 < limit; t += 2) {
      const auto& a = blocks_[t / 2];
      auto f = _mm512_maskz_cvtepu8_epi32(
          65535,
          _mm_loadu_si128(reinterpret_cast<const __m128i*>(a.feature.data())));
      auto id = _mm512_cmp_ps_mask(_mm512_permutex2var_ps(lo, f, hi),
                                   _mm512_loadu_ps(a.cut.data()), _CMP_GT_OQ);
      sum += values_[trees_[t].base + (id & 255)];
      sum += values_[trees_[t + 1].base + (id >> 8)];
    }
#endif
    for (; t < limit; ++t) {
      const auto& b = blocks_[t / kPack];
      auto offset = (t % kPack) * 8;
#if defined(__AVX2__)
#if defined(__AVX512F__)
      const auto f = _mm256_cvtepu8_epi32(_mm_loadl_epi64(
          reinterpret_cast<const __m128i*>(b.feature.data() + offset)));
      const auto selected = _mm512_permutex2var_ps(
          lo, _mm512_maskz_inserti64x4(255, _mm512_setzero_si512(), f, 0), hi);
      const auto features =
          _mm512_maskz_extractf64x4_pd(15, _mm512_castps_pd(selected), 0);
      const auto data = _mm256_castpd_ps(features);
#else
      const auto f = _mm256_loadu_si256(
          reinterpret_cast<const __m256i*>(b.feature.data()));
      auto data = _mm256_permutevar8x32_ps(lo, f);
      if (width_ > 8) {
        // Bit three selects the bank; the permutation uses bits zero to two.
        data = _mm256_blendv_ps(data, _mm256_permutevar8x32_ps(hi, f),
                                _mm256_castsi256_ps(_mm256_slli_epi32(f, 28)));
      }
      if (width_ > 16) {
        auto upper =
            _mm256_blendv_ps(_mm256_permutevar8x32_ps(third, f),
                             _mm256_permutevar8x32_ps(fourth, f),
                             _mm256_castsi256_ps(_mm256_slli_epi32(f, 28)));
        data = _mm256_blendv_ps(data, upper,
                                _mm256_castsi256_ps(_mm256_slli_epi32(f, 27)));
      }
#endif
      const auto id = _mm256_movemask_ps(_mm256_cmp_ps(
          data, _mm256_loadu_ps(b.cut.data() + offset), _CMP_GT_OQ));
#else
      const auto mask = [&](unsigned i) {
        const auto* f = b.feature.data() + offset + i;
        const auto data =
            _mm_setr_ps(row[f[0]], row[f[1]], row[f[2]], row[f[3]]);
        return _mm_movemask_ps(
            _mm_cmpgt_ps(data, _mm_loadu_ps(b.cut.data() + offset + i)));
      };
      const auto id = mask(0) | (mask(4) << 4);
#endif
      sum += values_[trees_[t].base + id];
    }
    return bias_[0] + scale_ * sum;
  }

  template <unsigned Depth>
  void batch(const float* input,
             std::size_t width,
             double* out,
             std::size_t limit) const {
    // Transpose once per 16 rows. Each lane then builds its own leaf index.
    alignas(64) float columns[32][16];
    for (std::size_t c = 0; c < width_; ++c) {
      for (unsigned r = 0; r < 16; ++r) {
        columns[c][r] = input[r * width + c];
      }
    }
#if defined(__AVX512F__)
    auto a = _mm512_setzero_pd(), b = _mm512_setzero_pd();
    for (std::size_t t = 0; t < limit; ++t) {
      const auto& block = blocks_[t / kPack];
      auto id = _mm512_setzero_si512();
      for (unsigned i = 0; i < Depth; ++i) {
        auto mask = _mm512_cmp_ps_mask(
            _mm512_load_ps(columns[block.feature[t % kPack * 8 + i]]),
            _mm512_set1_ps(block.cut[t % kPack * 8 + i]), _CMP_GT_OQ);
        id = _mm512_mask_add_epi32(id, mask, id, _mm512_set1_epi32(1 << i));
      }
      auto y = values_.data() + trees_[t].base;
      a = _mm512_add_pd(a,
                        _mm512_mask_i32gather_pd(
                            _mm512_setzero_pd(), 255,
                            _mm512_maskz_extracti64x4_epi64(15, id, 0), y, 8));
      b = _mm512_add_pd(b,
                        _mm512_mask_i32gather_pd(
                            _mm512_setzero_pd(), 255,
                            _mm512_maskz_extracti64x4_epi64(15, id, 1), y, 8));
    }
    _mm512_storeu_pd(out, a);
    _mm512_storeu_pd(out + 8, b);
#elif defined(__AVX2__)
    auto a = _mm256_setzero_pd(), b = _mm256_setzero_pd();
    auto c = _mm256_setzero_pd(), d = _mm256_setzero_pd();
    for (std::size_t t = 0; t < limit; ++t) {
      const auto& block = blocks_[t];
      auto lo = _mm256_setzero_ps(), hi = _mm256_setzero_ps();
      for (unsigned i = 0; i < Depth; ++i) {
        const auto* col = columns[block.feature[i]];
        const auto cut = _mm256_set1_ps(block.cut[i]);
        const auto bit = _mm256_castsi256_ps(_mm256_set1_epi32(1 << i));
        const auto left = _mm256_cmp_ps(_mm256_load_ps(col), cut, _CMP_GT_OQ);
        const auto right =
            _mm256_cmp_ps(_mm256_load_ps(col + 8), cut, _CMP_GT_OQ);
        lo = _mm256_or_ps(lo, _mm256_and_ps(left, bit));
        hi = _mm256_or_ps(hi, _mm256_and_ps(right, bit));
      }
      const auto* y = values_.data() + trees_[t].base;
      const auto x0 = _mm256_castps_si256(lo), x1 = _mm256_castps_si256(hi);
      a = _mm256_add_pd(a,
                        _mm256_i32gather_pd(y, _mm256_castsi256_si128(x0), 8));
      b = _mm256_add_pd(
          b, _mm256_i32gather_pd(y, _mm256_extracti128_si256(x0, 1), 8));
      c = _mm256_add_pd(c,
                        _mm256_i32gather_pd(y, _mm256_castsi256_si128(x1), 8));
      d = _mm256_add_pd(
          d, _mm256_i32gather_pd(y, _mm256_extracti128_si256(x1, 1), 8));
    }
    _mm256_storeu_pd(out, a);
    _mm256_storeu_pd(out + 4, b);
    _mm256_storeu_pd(out + 8, c);
    _mm256_storeu_pd(out + 12, d);
#else
    for (unsigned r = 0; r < 16; r += 4) {
      auto a = _mm_setzero_pd(), b = _mm_setzero_pd();
      for (std::size_t t = 0; t < limit; ++t) {
        const auto& block = blocks_[t];
        auto id = _mm_setzero_si128();
        for (unsigned i = 0; i < Depth; ++i) {
          const auto mask =
              _mm_cmpgt_ps(_mm_load_ps(columns[block.feature[i]] + r),
                           _mm_set1_ps(block.cut[i]));
          id = _mm_or_si128(id, _mm_and_si128(_mm_castps_si128(mask),
                                              _mm_set1_epi32(1 << i)));
        }
        const auto* y = values_.data() + trees_[t].base;
        alignas(16) int idx[4];
        _mm_store_si128(reinterpret_cast<__m128i*>(idx), id);
        a = _mm_add_pd(a, _mm_setr_pd(y[idx[0]], y[idx[1]]));
        b = _mm_add_pd(b, _mm_setr_pd(y[idx[2]], y[idx[3]]));
      }
      _mm_storeu_pd(out + r, a);
      _mm_storeu_pd(out + r + 2, b);
    }
#endif
    if (bias_[0] != 0 || scale_ != 1) {
      for (unsigned r = 0; r < 16; ++r) {
        out[r] = bias_[0] + scale_ * out[r];
      }
    }
  }
#endif

  template <bool PerTree, bool Accurate, bool Scalar = false>
  void score(std::span<const T> input,
             std::size_t rows,
             std::size_t width,
             std::span<double> out,
             std::size_t limit) const {
    if constexpr (!Scalar) {
      if (bias_.size() == 1) {
        return score<PerTree, Accurate, true>(input, rows, width, out, limit);
      }
    }
    const auto dimensions = Scalar ? 1 : bias_.size();
    const auto stride = PerTree ? offsets_[limit] : dimensions;
    constexpr std::size_t block = 64;
    std::conditional_t<Scalar, std::array<double, block>, std::vector<double>>
        correction;
    if constexpr (Accurate && !Scalar) {
      correction.resize(std::min(rows, block) * dimensions);
    }
    while (rows) {
      const auto n = std::min(rows, block);
      if constexpr (Accurate) {
        std::fill_n(correction.begin(), n * dimensions, 0.);
      }
      if constexpr (!PerTree) {
        std::fill_n(out.begin(), n * dimensions, 0.);
      }
      for (std::size_t t = 0; t < limit; ++t) {
        const auto& tree = trees_[t];
        std::array<std::size_t, block> index;
        std::fill_n(index.begin(), n, 0);
        for (std::size_t i = 0; i < tree.depth; ++i) {
          const auto& level = levels_[tree.start + i];
          for (std::size_t r = 0; r < n; ++r) {
            const T x = input[r * width + level.feature];
            const bool right = std::isnan(x)
                                   ? level.missing == MissingDirection::Right
                                   : (level.comparison == Comparison::Less
                                          ? x >= level.threshold
                                          : x > level.threshold);
            index[r] |= std::size_t(right) << i;
          }
        }
        for (std::size_t r = 0; r < n; ++r) {
          const auto* leaf = values_.data() + tree.base + index[r] * dimensions;
          if constexpr (PerTree) {
            std::copy_n(leaf, dimensions,
                        out.data() + r * stride + t * dimensions);
          } else {
            for (std::size_t d = 0; d < dimensions; ++d) {
              const auto j = r * stride + d;
              const double value = weights_[t] * leaf[d];
              if constexpr (Accurate) {
                detail::AddCompensated(out[j], correction[j], value);
              } else {
                out[j] += value;
              }
            }
          }
        }
      }
      if constexpr (!PerTree) {
        for (std::size_t r = 0; r < n; ++r) {
          for (std::size_t d = 0; d < dimensions; ++d) {
            const auto j = r * stride + d;
            if constexpr (Accurate) {
              out[j] += correction[j];
            }
            out[j] = bias_[d] + scale_ * out[j];
          }
        }
      }
      rows -= n;
      input = input.subspan(n * width);
      out = out.subspan(n * stride);
    }
  }

  void predict_impl(std::span<const T> input,
                    std::size_t rows,
                    std::size_t width,
                    std::span<double> out,
                    Accumulation mode,
                    std::size_t limit) const {
#if (defined(__AVX512F__) && defined(__AVX512BW__)) || defined(__AVX2__) || \
    (defined(__aarch64__) && defined(__ARM_NEON))
    if (mode == Accumulation::Fast && !codes_.empty()) {
      while (rows >= 64) {
        if (max_depth_ <= 5) {
          quantized<5>(input.data(), width, out.data(), limit);
        } else if (max_depth_ == 6) {
          quantized<6>(input.data(), width, out.data(), limit);
        } else {
          quantized<8>(input.data(), width, out.data(), limit);
        }
        rows -= 64;
        input = input.subspan(64 * width);
        out = out.subspan(64);
      }
#if defined(__aarch64__) && defined(__ARM_NEON)
      if (blocks_.empty() && rows >= 16) {
        const unsigned chunk = rows >= 48 ? 48 : (rows >= 32 ? 32 : 16);
        if (max_depth_ <= 5) {
          quantized<5>(input.data(), width, out.data(), limit, chunk);
        } else if (max_depth_ == 6) {
          quantized<6>(input.data(), width, out.data(), limit, chunk);
        } else {
          quantized<8>(input.data(), width, out.data(), limit, chunk);
        }
        rows -= chunk;
        input = input.subspan(chunk * width);
        out = out.subspan(chunk);
      }
#endif
    }
#endif
#if defined(__SSE2__) || (defined(__aarch64__) && defined(__ARM_NEON))
    if constexpr (std::is_same_v<T, float>) {
      if (!blocks_.empty() && mode == Accumulation::Fast) {
        std::size_t r = 0;
        for (; rows - r >= 16; r += 16) {
          auto x = input.data() + r * width;
          if (max_depth_ <= 5) {
            batch<5>(x, width, out.data() + r, limit);
          } else if (max_depth_ == 6) {
            batch<6>(x, width, out.data() + r, limit);
          } else {
            batch<8>(x, width, out.data() + r, limit);
          }
        }
        for (; r < rows; ++r) {
          out[r] = single(input.data() + r * width, limit);
        }
        return;
      }
    }
#endif
    if (mode == Accumulation::Accurate) {
      score<false, true>(input, rows, width, out, limit);
    } else {
      score<false, false>(input, rows, width, out, limit);
    }
  }
  void predict_per_tree_impl(std::span<const T> input,
                             std::size_t rows,
                             std::size_t width,
                             std::span<double> out,
                             std::size_t limit) const {
    score<true, false>(input, rows, width, out, limit);
  }
};
}  // namespace pixie::decision_tree
