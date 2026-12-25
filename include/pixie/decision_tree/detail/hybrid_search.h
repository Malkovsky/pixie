#pragma once

#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <vector>

#if (defined(__AVX512F__) && defined(__AVX512BW__)) || \
    (defined(__aarch64__) && defined(__ARM_NEON))
#if defined(__AVX512F__)
#include <immintrin.h>
#else
#include <arm_neon.h>
#endif

#include "pixie/decision_tree/detail/cohort.h"

namespace pixie::decision_tree::detail {

// One lane per sample. Each four-way level stores three planes of
// separators, so lanes at different nodes can still compare in parallel.
template <class T>
class HybridSearch {
  static constexpr bool kFloat = std::is_same_v<T, float>;
  using Key = std::conditional_t<kFloat, std::int32_t, std::int64_t>;
  static constexpr unsigned kLanes = 64 / sizeof(T);
  std::vector<Key> keys_;
  unsigned bits_ = 0;

  // Switch to binary when a plane would require too many register selects.
  static constexpr unsigned step(unsigned nodes, unsigned remaining) {
    return remaining >= 2 && nodes <= 16 ? 2 : 1;
  }

 public:
  void prepare(const cohort::Column<T>& column) {
    const auto& cuts = column.cuts;
    if (cuts.empty() || cuts.size() > 254) {
      return;
    }
    bits_ = std::bit_width(cuts.size());
    // Inaccessible separators rank above +infinity. Extra padding permits
    // a full vector load from the last short plane.
    keys_.assign((1u << bits_) - 1 + kLanes - 1,
                 std::numeric_limits<Key>::max());
    for (unsigned n = 1, b = bits_; b;) {
      const unsigned shift = step(n, b);
      b -= shift;
      for (unsigned k = 1; k < (1u << shift); ++k) {
        for (unsigned i = 0; i < n; ++i) {
          unsigned j = (((i << shift) + k) << b) - 1;
          if (j >= cuts.size()) {
            break;
          }
          auto [v, inclusive] = cuts[j];
          // Signed sortable IEEE keys fold both zeros. Equality crosses a
          // strict cut; an inclusive cut needs the next representable key.
          Key r = std::bit_cast<Key>(v);
          keys_[k * n - 1 + i] =
              (r < 0 ? std::numeric_limits<Key>::min() - r : r) + inclusive;
        }
      }
      n <<= shift;
    }
  }
  bool empty() const noexcept { return keys_.empty(); }
  std::size_t size_bytes() const noexcept {
    return keys_.capacity() * sizeof(Key);
  }

  // Requires a prepared nonempty table. Write 64 ranks, reserving 255 for NaN.
  void encode(const T* p, std::size_t width, std::uint8_t* out) const {
    encode_n(p, width, out, 64);
  }

  // Requires count to be a multiple of 16 in [16, 64].
  void encode_n(const T* p,
                std::size_t width,
                std::uint8_t* out,
                unsigned count) const {
    switch (bits_) {
      case 1:
        return run<1>(p, width, out, count);
      case 2:
        return run<2>(p, width, out, count);
      case 3:
        return run<3>(p, width, out, count);
      case 4:
        return run<4>(p, width, out, count);
      case 5:
        return run<5>(p, width, out, count);
      case 6:
        return run<6>(p, width, out, count);
      case 7:
        return run<7>(p, width, out, count);
      default:
        return run<8>(p, width, out, count);
    }
  }

 private:
#if defined(__AVX512F__) && defined(__AVX512BW__)
  static __m512i splat(Key x) {
    if constexpr (kFloat) {
      return _mm512_set1_epi32(x);
    } else {
      return _mm512_set1_epi64(x);
    }
  }
  static auto ge(__m512i x, __m512i y) {
    if constexpr (kFloat) {
      return _mm512_cmpge_epi32_mask(x, y);
    } else {
      return _mm512_cmpge_epi64_mask(x, y);
    }
  }
  static __m512i increment(__m512i x, unsigned mask) {
    if constexpr (kFloat) {
      return _mm512_mask_add_epi32(x, mask, x, splat(1));
    } else {
      return _mm512_mask_add_epi64(x, mask, x, splat(1));
    }
  }
  template <unsigned N>
  static __m512i lookup(const Key* p, __m512i idx) {
    if constexpr (N == 1) {
      return splat(*p);
    } else if constexpr (N <= kLanes) {
      auto v = _mm512_loadu_si512(p);
      if constexpr (kFloat) {
        return _mm512_maskz_permutexvar_epi32(0xffff, idx, v);
      } else {
        return _mm512_maskz_permutexvar_epi64(0xff, idx, v);
      }
    } else if constexpr (N == 2 * kLanes) {
      auto a = _mm512_loadu_si512(p), b = _mm512_loadu_si512(p + kLanes);
      if constexpr (kFloat) {
        return _mm512_permutex2var_epi32(a, idx, b);
      } else {
        return _mm512_permutex2var_epi64(a, idx, b);
      }
    } else if constexpr (N <= 8 * kLanes) {
      auto lo = lookup<N / 2>(p, idx), hi = lookup<N / 2>(p + N / 2, idx);
      if constexpr (kFloat) {
        return _mm512_mask_blend_epi32(
            _mm512_test_epi32_mask(idx, splat(N / 2)), lo, hi);
      } else {
        return _mm512_mask_blend_epi64(
            _mm512_test_epi64_mask(idx, splat(N / 2)), lo, hi);
      }
    } else {
      return _mm512_mask_i64gather_epi64(_mm512_setzero_si512(), 0xff, idx, p,
                                         8);
    }
  }
  template <unsigned N, unsigned B>
  static inline __m512i descend(const Key* base, __m512i x, __m512i idx) {
    constexpr unsigned shift = step(N, B);
    // N-1 separators precede this level. Append the number of crossed
    // separators to each lane's path, one or two bits at a time.
    auto p = base + N - 1;
    // The path fits in eight bits, so 64-bit lanes keep a zero upper half.
    auto next = _mm512_maskz_slli_epi32(0xffff, idx, shift);
    next = increment(next, ge(x, lookup<N>(p, idx)));
    if constexpr (shift == 2) {
      next = increment(next, ge(x, lookup<N>(p + N, idx)));
      next = increment(next, ge(x, lookup<N>(p + 2 * N, idx)));
    }
    if constexpr (B == shift) {
      return next;
    } else {
      return descend<N << shift, B - shift>(base, x, next);
    }
  }
  template <unsigned B>
  void run(const T* p, std::size_t w, std::uint8_t* out, unsigned count) const {
#pragma GCC unroll 8
    for (unsigned i = 0; i < count; i += kLanes) {
      const auto q = p + i * w;
      __m512i x;
      unsigned nan;
      if constexpr (kFloat) {
        auto v = w == 1
                     ? _mm512_loadu_ps(q)
                     : _mm512_setr_ps(q[0], q[w], q[2 * w], q[3 * w], q[4 * w],
                                      q[5 * w], q[6 * w], q[7 * w], q[8 * w],
                                      q[9 * w], q[10 * w], q[11 * w], q[12 * w],
                                      q[13 * w], q[14 * w], q[15 * w]);
        nan = _mm512_cmp_ps_mask(v, v, _CMP_UNORD_Q);
        auto r = _mm512_castps_si512(v);
        x = _mm512_mask_sub_epi32(r, _mm512_cmplt_epi32_mask(r, splat(0)),
                                  splat(INT32_MIN), r);
      } else {
        auto v = w == 1
                     ? _mm512_loadu_pd(q)
                     : _mm512_setr_pd(q[0], q[w], q[2 * w], q[3 * w], q[4 * w],
                                      q[5 * w], q[6 * w], q[7 * w]);
        nan = _mm512_cmp_pd_mask(v, v, _CMP_UNORD_Q);
        auto r = _mm512_castpd_si512(v);
        x = _mm512_mask_sub_epi64(r, _mm512_cmplt_epi64_mask(r, splat(0)),
                                  splat(INT64_MIN), r);
      }
      auto y = descend<1, B>(keys_.data(), x, _mm512_setzero_si512());
      if constexpr (kFloat) {
        _mm512_mask_cvtepi32_storeu_epi8(out + i, 0xffff,
                                         _mm512_mask_set1_epi32(y, nan, 255));
      } else {
        _mm512_mask_cvtepi64_storeu_epi8(out + i, 0xff,
                                         _mm512_mask_set1_epi64(y, nan, 255));
      }
    }
  }
#else
  // Advance four NEON vectors together so each 64-byte TBL bank loads once.
  template <unsigned N>
  static inline void step_plane_f32(const std::int32_t* p,
                                    const int32x4_t (&x)[4],
                                    const uint32x4_t (&idx)[4],
                                    uint32x4_t (&next)[4]) {
    if constexpr (N == 1) {
      const int32x4_t key = vdupq_n_s32(*p);
      for (unsigned g = 0; g < 4; ++g) {
        next[g] = vsubq_u32(next[g], vcgeq_s32(x[g], key));
      }
    } else if constexpr (N <= 64) {
      constexpr unsigned kBlocks = (N + 15) / 16;
      uint8x16x4_t tbl[kBlocks];
      const auto* bytes = reinterpret_cast<const std::uint8_t*>(p);
      for (unsigned b = 0; b < kBlocks; ++b) {
        tbl[b] = vld1q_u8_x4(bytes + 64 * b);
      }
      const uint32x4_t base_bytes = vdupq_n_u32(0x03020100u);
      for (unsigned g = 0; g < 4; ++g) {
        const uint8x16_t bidx =
            vreinterpretq_u8_u32(vmlaq_n_u32(base_bytes, idx[g], 0x04040404u));
        uint8x16_t res = vqtbl4q_u8(tbl[0], bidx);
        for (unsigned b = 1; b < kBlocks; ++b) {
          res = vqtbx4q_u8(res, tbl[b], veorq_u8(bidx, vdupq_n_u8(64 * b)));
        }
        next[g] =
            vsubq_u32(next[g], vcgeq_s32(x[g], vreinterpretq_s32_u8(res)));
      }
    } else {
      for (unsigned g = 0; g < 4; ++g) {
        const int32x4_t key = {
            p[vgetq_lane_u32(idx[g], 0)], p[vgetq_lane_u32(idx[g], 1)],
            p[vgetq_lane_u32(idx[g], 2)], p[vgetq_lane_u32(idx[g], 3)]};
        next[g] = vsubq_u32(next[g], vcgeq_s32(x[g], key));
      }
    }
  }

  template <unsigned N, unsigned B>
  static inline void descend_f32(const std::int32_t* base,
                                 const int32x4_t (&x)[4],
                                 uint32x4_t (&idx)[4]) {
    constexpr unsigned shift = step(N, B);
    const auto* p = base + N - 1;
    uint32x4_t next[4];
    for (unsigned g = 0; g < 4; ++g) {
      next[g] = vshlq_n_u32(idx[g], shift);
    }
    step_plane_f32<N>(p, x, idx, next);
    if constexpr (shift == 2) {
      step_plane_f32<N>(p + N, x, idx, next);
      step_plane_f32<N>(p + 2 * N, x, idx, next);
    }
    for (unsigned g = 0; g < 4; ++g) {
      idx[g] = next[g];
    }
    if constexpr (B > shift) {
      descend_f32<N << shift, B - shift>(base, x, idx);
    }
  }

  template <unsigned N>
  static inline void step_plane_f64(const std::int64_t* p,
                                    const int64x2_t (&x)[4],
                                    const uint64x2_t (&idx)[4],
                                    uint64x2_t (&next)[4]) {
    if constexpr (N == 1) {
      const int64x2_t key = vdupq_n_s64(*p);
      for (unsigned g = 0; g < 4; ++g) {
        next[g] = vsubq_u64(next[g], vcgeq_s64(x[g], key));
      }
    } else if constexpr (N <= 32) {
      constexpr unsigned kBlocks = (N + 7) / 8;
      uint8x16x4_t tbl[kBlocks];
      const auto* bytes = reinterpret_cast<const std::uint8_t*>(p);
      for (unsigned b = 0; b < kBlocks; ++b) {
        tbl[b] = vld1q_u8_x4(bytes + 64 * b);
      }
      const uint8x16_t base_bytes =
          vreinterpretq_u8_u64(vdupq_n_u64(0x0706050403020100ULL));
      const uint8x16_t rep_mask = vreinterpretq_u8_u64(
          vcombine_u64(vcreate_u64(0ULL), vcreate_u64(0x0808080808080808ULL)));
      for (unsigned g = 0; g < 4; ++g) {
        const uint8x16_t rep =
            vqtbl1q_u8(vreinterpretq_u8_u64(idx[g]), rep_mask);
        const uint8x16_t bidx = vaddq_u8(base_bytes, vshlq_n_u8(rep, 3));
        uint8x16_t res = vqtbl4q_u8(tbl[0], bidx);
        for (unsigned b = 1; b < kBlocks; ++b) {
          res = vqtbx4q_u8(res, tbl[b], veorq_u8(bidx, vdupq_n_u8(64 * b)));
        }
        next[g] =
            vsubq_u64(next[g], vcgeq_s64(x[g], vreinterpretq_s64_u8(res)));
      }
    } else {
      for (unsigned g = 0; g < 4; ++g) {
        const int64x2_t key = {p[vgetq_lane_u64(idx[g], 0)],
                               p[vgetq_lane_u64(idx[g], 1)]};
        next[g] = vsubq_u64(next[g], vcgeq_s64(x[g], key));
      }
    }
  }

  template <unsigned N, unsigned B>
  static inline void descend_f64(const std::int64_t* base,
                                 const int64x2_t (&x)[4],
                                 uint64x2_t (&idx)[4]) {
    constexpr unsigned shift = step(N, B);
    const auto* p = base + N - 1;
    uint64x2_t next[4];
    for (unsigned g = 0; g < 4; ++g) {
      next[g] = vshlq_n_u64(idx[g], shift);
    }
    step_plane_f64<N>(p, x, idx, next);
    if constexpr (shift == 2) {
      step_plane_f64<N>(p + N, x, idx, next);
      step_plane_f64<N>(p + 2 * N, x, idx, next);
    }
    for (unsigned g = 0; g < 4; ++g) {
      idx[g] = next[g];
    }
    if constexpr (B > shift) {
      descend_f64<N << shift, B - shift>(base, x, idx);
    }
  }

  template <unsigned B>
  void run(const T* p, std::size_t w, std::uint8_t* out, unsigned count) const {
    if constexpr (kFloat) {
      const uint32x4_t sign_bit = vdupq_n_u32(0x80000000u);
      const uint32x4_t nan_rank = vdupq_n_u32(255u);
      for (unsigned i = 0; i < count; i += 16) {
        int32x4_t x[4];
        uint32x4_t ord[4];
        uint32x4_t idx[4]{};
        for (unsigned g = 0; g < 4; ++g) {
          const auto* q = p + (i + 4 * g) * w;
          const float32x4_t v =
              w == 1 ? vld1q_f32(q)
                     : float32x4_t{q[0], q[w], q[2 * w], q[3 * w]};
          ord[g] = vceqq_f32(v, v);
          const int32x4_t r = vreinterpretq_s32_f32(v);
          const int32x4_t flipped = vreinterpretq_s32_u32(
              vsubq_u32(sign_bit, vreinterpretq_u32_s32(r)));
          x[g] = vbslq_s32(vcltzq_s32(r), flipped, r);
        }
        descend_f32<1, B>(keys_.data(), x, idx);
        for (unsigned g = 0; g < 4; ++g) {
          idx[g] = vbslq_u32(ord[g], idx[g], nan_rank);
        }
        const uint16x8_t p01 =
            vcombine_u16(vmovn_u32(idx[0]), vmovn_u32(idx[1]));
        const uint16x8_t p23 =
            vcombine_u16(vmovn_u32(idx[2]), vmovn_u32(idx[3]));
        vst1q_u8(out + i, vcombine_u8(vmovn_u16(p01), vmovn_u16(p23)));
      }
    } else {
      const uint64x2_t sign_bit = vdupq_n_u64(0x8000000000000000ULL);
      const uint64x2_t nan_rank = vdupq_n_u64(255ULL);
      for (unsigned i = 0; i < count; i += 8) {
        int64x2_t x[4];
        uint64x2_t ord[4];
        uint64x2_t idx[4]{};
        for (unsigned g = 0; g < 4; ++g) {
          const auto* q = p + (i + 2 * g) * w;
          const float64x2_t v = w == 1 ? vld1q_f64(q) : float64x2_t{q[0], q[w]};
          ord[g] = vceqq_f64(v, v);
          const int64x2_t r = vreinterpretq_s64_f64(v);
          const int64x2_t flipped = vreinterpretq_s64_u64(
              vsubq_u64(sign_bit, vreinterpretq_u64_s64(r)));
          x[g] = vbslq_s64(vcltzq_s64(r), flipped, r);
        }
        descend_f64<1, B>(keys_.data(), x, idx);
        for (unsigned g = 0; g < 4; ++g) {
          idx[g] = vbslq_u64(ord[g], idx[g], nan_rank);
        }
        const uint32x4_t p01 =
            vcombine_u32(vmovn_u64(idx[0]), vmovn_u64(idx[1]));
        const uint32x4_t p23 =
            vcombine_u32(vmovn_u64(idx[2]), vmovn_u64(idx[3]));
        const uint16x8_t p16 = vcombine_u16(vmovn_u32(p01), vmovn_u32(p23));
        vst1_u8(out + i, vmovn_u16(p16));
      }
    }
  }
#endif
};
}  // namespace pixie::decision_tree::detail
#endif
