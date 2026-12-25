#pragma once

#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <vector>

#if defined(__AVX512F__) && defined(__AVX512BW__)
#include <immintrin.h>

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
    switch (bits_) {
      case 1:
        return run<1>(p, width, out);
      case 2:
        return run<2>(p, width, out);
      case 3:
        return run<3>(p, width, out);
      case 4:
        return run<4>(p, width, out);
      case 5:
        return run<5>(p, width, out);
      case 6:
        return run<6>(p, width, out);
      case 7:
        return run<7>(p, width, out);
      default:
        return run<8>(p, width, out);
    }
  }

 private:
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
  void run(const T* p, std::size_t w, std::uint8_t* out) const {
#pragma GCC unroll 8
    for (unsigned i = 0; i < 64; i += kLanes) {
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
};
}  // namespace pixie::decision_tree::detail
#endif
