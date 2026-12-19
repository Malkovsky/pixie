#pragma once

#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <span>
#include <type_traits>

#if defined(__AVX512F__) || defined(__AVX2__)
#include <immintrin.h>
#endif

namespace pixie::decision_tree::detail {

/// Return the one-hot destination for BFS decisions, with leftmost at bit 0.
template <unsigned Height>
inline unsigned decode(unsigned decisions) noexcept {
  static_assert(Height == 3 || Height == 4);
  constexpr unsigned count = 1u << Height;
  using Bits = std::conditional_t<Height == 3, std::uint8_t, std::uint16_t>;
  struct Paths {
    std::array<Bits, count> relevant{};
    std::array<Bits, count> required{};
  };
  static constexpr auto paths = [] {
    Paths masks;
    for (unsigned dest = 0; dest < count; ++dest) {
      // Destination bits give the path from the root, most significant first.
      unsigned node = 0;
      for (unsigned h = Height; h > 0; --h) {
        const unsigned right = (dest >> (h - 1)) & 1u;
        masks.relevant[dest] |= 1u << node;
        masks.required[dest] |= right << node;
        node = 2 * node + 1 + right;
      }
    }
    return masks;
  }();

#if defined(__AVX2__)
  if constexpr (Height == 3) {
    const auto relevant = _mm_loadl_epi64(
        reinterpret_cast<const __m128i*>(paths.relevant.data()));
    const auto required = _mm_loadl_epi64(
        reinterpret_cast<const __m128i*>(paths.required.data()));
    const auto bits = _mm_and_si128(_mm_set1_epi8(decisions), relevant);
    return _mm_movemask_epi8(_mm_cmpeq_epi8(bits, required)) & 255u;
  } else {
    const auto relevant = _mm256_loadu_si256(
        reinterpret_cast<const __m256i*>(paths.relevant.data()));
    const auto required = _mm256_loadu_si256(
        reinterpret_cast<const __m256i*>(paths.required.data()));
    const auto bits = _mm256_and_si256(_mm256_set1_epi16(decisions), relevant);
#if defined(__AVX512BW__) && defined(__AVX512VL__)
    return _mm256_cmpeq_epi16_mask(bits, required);
#else
    const auto hits = _mm256_cmpeq_epi16(bits, required);
    return _mm_movemask_epi8(_mm_packs_epi16(
        _mm256_castsi256_si128(hits), _mm256_extracti128_si256(hits, 1)));
#endif
  }
#else
  unsigned result = 0;
  for (unsigned i = 0; i < count; ++i) {
    if ((decisions & paths.relevant[i]) == paths.required[i]) {
      result |= 1u << i;
    }
  }
  return result;
#endif
}

#if defined(__AVX2__) && !defined(__AVX512F__)
template <class Id>
inline __m256i feature_indices(const Id* ids) noexcept {
  const auto* p = reinterpret_cast<const __m128i*>(ids);
  if constexpr (sizeof(Id) == 1) {
    return _mm256_cvtepu8_epi32(_mm_loadl_epi64(p));
  } else {
    return _mm256_cvtepu16_epi32(_mm_loadu_si128(p));
  }
}
#endif

/// Cache up to 32 features in registers (float only on AVX2). Masked tails
/// never read past the span. For other rows, independent scalar loads avoid
/// the gather latency on the dependent tile-to-tile path.
template <class T>
struct Row {
  const T* data;
  std::size_t width;
#if defined(__AVX512F__) && defined(__AVX2__)
  __m512i bank[32 * sizeof(T) / 64]{};
#elif defined(__AVX2__)
  __m256 bank[4]{};
#endif
  explicit Row(std::span<const T> row) noexcept
      : data(row.data()), width(row.size()) {
    if (width > 32) {
      return;
    }
#if defined(__AVX512F__) && defined(__AVX2__)
    constexpr unsigned lanes = 64 / sizeof(T);
    for (unsigned i = 0; i < 32; i += lanes) {
      if (i >= width) {
        break;
      }
      const auto mask = ((1ull << width) - 1) >> i;
      if constexpr (sizeof(T) == 4) {
        bank[i / lanes] = _mm512_maskz_loadu_epi32(mask, data + i);
      } else {
        bank[i / lanes] = _mm512_maskz_loadu_epi64(mask, data + i);
      }
    }
#elif defined(__AVX2__)
    if constexpr (std::is_same_v<T, float>) {
      for (int i = 0; i < 32; i += 8) {
        if (unsigned(i) >= width) {
          break;
        }
        const auto mask =
            _mm256_cmpgt_epi32(_mm256_set1_epi32(int(width) - i),
                               _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7));
        bank[i / 8] = _mm256_maskload_ps(data + i, mask);
      }
    }
#endif
  }
};

// Bits=-1: numerical. Bits=0: one-hot test against transposed answers.
// Otherwise shift the low Bits by (translated ID - high byte). A full
// word has implicit base zero. Oversize SIMD shifts return zero.
#if defined(__AVX2__)
template <int Bits, bool Single>
inline auto membership(auto x, auto predicate) noexcept {
  constexpr int width = Single ? 32 : 64;
  if constexpr (Bits == 0) {
    return x & predicate;
  } else if constexpr (sizeof(x) == 64) {
    if constexpr (Single) {
      if constexpr (Bits != width) {
        x = _mm512_sub_epi32(x, _mm512_maskz_srli_epi32(0xffff, predicate, 24));
        predicate &= _mm512_set1_epi32(0xffffff);
      }
      return _mm512_maskz_srlv_epi32(0xffff, predicate, x) &
             _mm512_set1_epi32(1);
    } else {
      if constexpr (Bits != width) {
        x = _mm512_sub_epi64(x, _mm512_maskz_srli_epi64(255, predicate, 56));
        predicate &= _mm512_set1_epi64(0xffffffffffffffll);
      }
      return _mm512_maskz_srlv_epi64(255, predicate, x) & _mm512_set1_epi64(1);
    }
  } else if constexpr (Single) {
    if constexpr (Bits != width) {
      x = _mm256_sub_epi32(x, _mm256_srli_epi32(predicate, 24));
      predicate &= _mm256_set1_epi32(0xffffff);
    }
    return _mm256_srlv_epi32(predicate, x) & _mm256_set1_epi32(1);
  } else {
    if constexpr (Bits != width) {
      x = _mm256_sub_epi64(x, _mm256_srli_epi64(predicate, 56));
      predicate &= _mm256_set1_epi64x(0xffffffffffffffll);
    }
    return _mm256_srlv_epi64(predicate, x) & _mm256_set1_epi64x(1);
  }
}
#endif

/// Return right-turn bits in lane order. All IDs, including padding, must
/// index row. The final lane is reserved for the categorical mask.
template <int Bits = -1, class Tile, class T>
inline unsigned decisions(const Tile& tile, const Row<T>& input) noexcept {
  const auto* row = input.data;
  constexpr bool single = std::is_same_v<T, float>;
  static_assert(single || std::is_same_v<T, double>);
  constexpr unsigned slots = std::tuple_size_v<decltype(tile.features)>;
  static_assert(slots == 16 || slots == 8);
  const auto* ids = tile.features.data();
  const T* thresholds = tile.thresholds.data();
  unsigned greater = 0;
  unsigned equal = 0;
  unsigned nan = 0;
  using Word = std::conditional_t<single, std::uint32_t, std::uint64_t>;
  unsigned categorical = 0, member = 0;
  if constexpr (Bits >= 0) {
    categorical = std::bit_cast<Word>(tile.thresholds.back());
  }

#if defined(__AVX512F__) && defined(__AVX2__)
  if constexpr (single) {
    __m512i indices;
    if constexpr (slots == 8) {
      static_assert(sizeof(*ids) == 1);
      indices = _mm512_maskz_cvtepu8_epi32(
          255, _mm_loadl_epi64(reinterpret_cast<const __m128i*>(ids)));
    } else if constexpr (sizeof(*ids) == 1) {
      indices = _mm512_maskz_cvtepu8_epi32(
          0xffff, _mm_loadu_si128(reinterpret_cast<const __m128i*>(ids)));
    } else {
      indices = _mm512_maskz_cvtepu16_epi32(
          0xffff, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(ids)));
    }
    __m512 x;
    if (input.width <= 32) {
      x = _mm512_castsi512_ps(
          _mm512_permutex2var_epi32(input.bank[0], indices, input.bank[1]));
    } else if constexpr (slots == 8) {
      x = _mm512_zextps256_ps512(
          _mm256_setr_ps(row[ids[0]], row[ids[1]], row[ids[2]], row[ids[3]],
                         row[ids[4]], row[ids[5]], row[ids[6]], row[ids[7]]));
    } else {
      x = _mm512_setr_ps(row[ids[0]], row[ids[1]], row[ids[2]], row[ids[3]],
                         row[ids[4]], row[ids[5]], row[ids[6]], row[ids[7]],
                         row[ids[8]], row[ids[9]], row[ids[10]], row[ids[11]],
                         row[ids[12]], row[ids[13]], row[ids[14]],
                         row[ids[15]]);
    }
    const auto t = _mm512_maskz_loadu_ps((1u << slots) - 1, thresholds);
    if constexpr (Bits >= 0) {
      auto m = membership<Bits, true>(_mm512_castps_si512(x),
                                      _mm512_castps_si512(t));
      member = _mm512_test_epi32_mask(m, m);
    }
    const auto numeric = ~categorical & ((1u << slots) - 1);
    greater = _mm512_mask_cmp_ps_mask(numeric, x, t, _CMP_GT_OQ);
    equal = _mm512_mask_cmp_ps_mask(numeric, x, t, _CMP_EQ_OQ);
    nan = _mm512_mask_cmp_ps_mask(numeric, x, x, _CMP_UNORD_Q);
  } else {
    for (unsigned i = 0; i < slots; i += 8) {
      __m512d x;
      if (input.width <= 32) {
        const auto idx =
            sizeof(*ids) == 1
                ? _mm512_maskz_cvtepu8_epi64(
                      255, _mm_loadl_epi64(
                               reinterpret_cast<const __m128i*>(ids + i)))
                : _mm512_maskz_cvtepu16_epi64(
                      255, _mm_loadu_si128(
                               reinterpret_cast<const __m128i*>(ids + i)));
        x = _mm512_castsi512_pd(
            _mm512_permutex2var_epi64(input.bank[0], idx, input.bank[1]));
        // A two-source permute reads 16 doubles. Bit 4 selects the pair.
        if (input.width > 16) {
          auto hi = _mm512_castsi512_pd(
              _mm512_permutex2var_epi64(input.bank[2], idx, input.bank[3]));
          x = _mm512_mask_blend_pd(
              _mm512_test_epi64_mask(idx, _mm512_set1_epi64(16)), x, hi);
        }
      } else {
        x = _mm512_setr_pd(row[ids[i]], row[ids[i + 1]], row[ids[i + 2]],
                           row[ids[i + 3]], row[ids[i + 4]], row[ids[i + 5]],
                           row[ids[i + 6]], row[ids[i + 7]]);
      }
      const auto t = _mm512_loadu_pd(thresholds + i);
      if constexpr (Bits >= 0) {
        auto m = membership<Bits, false>(_mm512_castpd_si512(x),
                                         _mm512_castpd_si512(t));
        member |= _mm512_test_epi64_mask(m, m) << i;
      }
      const auto numeric = (~categorical) >> i;
      greater |= _mm512_mask_cmp_pd_mask(numeric, x, t, _CMP_GT_OQ) << i;
      equal |= _mm512_mask_cmp_pd_mask(numeric, x, t, _CMP_EQ_OQ) << i;
      nan |= _mm512_mask_cmp_pd_mask(numeric, x, x, _CMP_UNORD_Q) << i;
    }
  }
#elif defined(__AVX2__)
  if constexpr (single) {
    for (unsigned i = 0; i < slots; i += 8) {
      auto idx = feature_indices(ids + i);
      __m256 x;
      if (input.width <= 32) {
        // Low three bits permute within one bank. Move bits 3 and 4 to
        // the sign position to select the bank and then the bank pair.
        const auto choose = [&](unsigned j) {
          return _mm256_blendv_ps(
              _mm256_permutevar8x32_ps(input.bank[j], idx),
              _mm256_permutevar8x32_ps(input.bank[j + 1], idx),
              _mm256_castsi256_ps(_mm256_slli_epi32(idx, 28)));
        };
        x = choose(0);
        if (input.width > 16) {
          x = _mm256_blendv_ps(x, choose(2),
                               _mm256_castsi256_ps(_mm256_slli_epi32(idx, 27)));
        }
      } else {
        x = _mm256_setr_ps(row[ids[i]], row[ids[i + 1]], row[ids[i + 2]],
                           row[ids[i + 3]], row[ids[i + 4]], row[ids[i + 5]],
                           row[ids[i + 6]], row[ids[i + 7]]);
      }
      auto t = _mm256_loadu_ps(thresholds + i);
      if constexpr (Bits >= 0) {
        auto m = membership<Bits, true>(_mm256_castps_si256(x),
                                        _mm256_castps_si256(t));
        member |= (255u ^ _mm256_movemask_ps(_mm256_castsi256_ps(
                              _mm256_cmpeq_epi32(m, _mm256_setzero_si256()))))
                  << i;
        // Keep arbitrary bitmap payloads (including signaling NaNs) out of FP
        // comparisons.
        auto mask = _mm256_castsi256_ps(_mm256_cmpeq_epi32(
            _mm256_and_si256(_mm256_set1_epi32(categorical >> i),
                             _mm256_setr_epi32(1, 2, 4, 8, 16, 32, 64, 128)),
            _mm256_setzero_si256()));
        x = _mm256_and_ps(mask, x);
        t = _mm256_and_ps(mask, t);
      }
      greater |= _mm256_movemask_ps(_mm256_cmp_ps(x, t, _CMP_GT_OQ)) << i;
      equal |= _mm256_movemask_ps(_mm256_cmp_ps(x, t, _CMP_EQ_OQ)) << i;
      nan |= _mm256_movemask_ps(_mm256_cmp_ps(x, x, _CMP_UNORD_Q)) << i;
    }
  } else {
    for (unsigned i = 0; i < slots; i += 4) {
      auto x = _mm256_setr_pd(row[ids[i]], row[ids[i + 1]], row[ids[i + 2]],
                              row[ids[i + 3]]);
      auto t = _mm256_loadu_pd(thresholds + i);
      if constexpr (Bits >= 0) {
        auto m = membership<Bits, false>(_mm256_castpd_si256(x),
                                         _mm256_castpd_si256(t));
        member |= (15u ^ _mm256_movemask_pd(_mm256_castsi256_pd(
                             _mm256_cmpeq_epi64(m, _mm256_setzero_si256()))))
                  << i;
        auto mask = _mm256_castsi256_pd(_mm256_cmpeq_epi64(
            _mm256_and_si256(_mm256_set1_epi64x(categorical >> i),
                             _mm256_setr_epi64x(1, 2, 4, 8)),
            _mm256_setzero_si256()));
        x = _mm256_and_pd(mask, x);
        t = _mm256_and_pd(mask, t);
      }
      greater |= _mm256_movemask_pd(_mm256_cmp_pd(x, t, _CMP_GT_OQ)) << i;
      equal |= _mm256_movemask_pd(_mm256_cmp_pd(x, t, _CMP_EQ_OQ)) << i;
      nan |= _mm256_movemask_pd(_mm256_cmp_pd(x, x, _CMP_UNORD_Q)) << i;
    }
  }
#else
  for (unsigned i = 0; i < slots - 1; ++i) {
    const T x = row[ids[i]];
    if constexpr (Bits >= 0) {
      if (categorical & (1u << i)) {
        const Word id = std::bit_cast<Word>(x),
                   p = std::bit_cast<Word>(thresholds[i]);
        if constexpr (Bits == 0) {
          member |= unsigned((id & p) != 0) << i;
        } else {
          const Word relative =
              id - (Bits == sizeof(T) * 8 ? 0 : p >> (sizeof(T) * 8 - 8));
          if (relative < Bits) {
            member |= unsigned((p >> relative) & 1) << i;
          }
        }
        continue;
      }
    }
    greater |= unsigned(x > thresholds[i]) << i;
    equal |= unsigned(x == thresholds[i]) << i;
    nan |= unsigned(std::isnan(x)) << i;
  }
#endif
  const unsigned numeric =
      greater | (equal & tile.strict) | (nan & tile.nan_right);
  return (numeric & ~categorical) | (categorical & ~member);
}

/// Evaluate a complete tile, returning its one-hot exit.
template <int Bits = -1, class Tile, class T>
inline unsigned match(const Tile& tile, const Row<T>& input) noexcept {
  constexpr unsigned slots = std::tuple_size_v<decltype(tile.features)>;
  return decode<slots == 16 ? 4 : 3>(decisions<Bits>(tile, input));
}

}  // namespace pixie::decision_tree::detail
