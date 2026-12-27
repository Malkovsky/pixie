#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

#if defined(__AVX512BW__) || defined(__AVX2__) || defined(__SSE2__)
#include <immintrin.h>
#elif defined(__aarch64__) && defined(__ARM_NEON)
#include <arm_neon.h>
#endif

namespace pixie::decision_tree::detail::cohort {

using Byte = std::uint8_t;
using Mask = std::uint64_t;
#if defined(__AVX512BW__)
inline constexpr unsigned lanes = 64;
#elif defined(__AVX2__)
inline constexpr unsigned lanes = 32;
#else
inline constexpr unsigned lanes = 16;
#endif
using Plane = std::array<Byte, lanes>;

template <class T>
struct Column {
  using Cut = std::pair<T, bool>;  // Strict precedes inclusive at equality.
  std::vector<Cut> cuts;
  std::vector<std::uint32_t> ids;
  std::uint32_t source;
  unsigned digits;

  void prepare() {
    auto unique = [](auto& v) {
      std::sort(v.begin(), v.end());
      v.erase(std::unique(v.begin(), v.end()), v.end());
      v.shrink_to_fit();
    };
    unique(cuts);
    unique(ids);
    // Unknown categories rank zero. Numeric NaN is the all-ones word.
    digits =
        (std::bit_width(cuts.empty() ? ids.size() : cuts.size() + 1) + 7) / 8;
  }

  std::uint64_t category(std::uint32_t id) const {
    auto it = std::lower_bound(ids.begin(), ids.end(), id);
    return it != ids.end() && *it == id ? 1 + (it - ids.begin()) : 0;
  }

  std::uint64_t encode(T x) const {
    if (cuts.empty()) {
      return x > T(-1) && x < T(0x1p32) ? category(std::uint32_t(x)) : 0;
    }
    if (std::isnan(x)) {
      return UINT64_MAX;
    }
    return std::lower_bound(cuts.begin(), cuts.end(), Cut{x, true}) -
           cuts.begin();
  }
};

// Set bits name accepted terminal bytes or occupied child prefixes. Children
// of the same prefix are contiguous, in increasing byte order.
struct Bitmap {
  Mask bits[4]{};
  std::size_t base = 0;
};

inline void BuildBitmap(std::vector<Bitmap>& pool,
                        std::size_t node,
                        std::span<const Mask> sorted,
                        unsigned shift) {
  unsigned count = 0;
  for (auto id : sorted) {
    const Byte b = id >> shift;
    auto& word = pool[node].bits[b / 64];
    Mask bit = Mask{1} << (b % 64);
    count += !(word & bit);
    word |= bit;
  }
  if (!shift) {
    return;
  }
  auto child = pool.size();
  pool[node].base = child;
  pool.resize(child + count);
  while (!sorted.empty()) {
    std::size_t n = 1;
    while (n < sorted.size() && (sorted[n] >> shift) == (sorted[0] >> shift)) {
      ++n;
    }
    BuildBitmap(pool, child++, sorted.first(n), shift - 8);
    sorted = sorted.subspan(n);
  }
}

struct Comparison {
  Mask greater, equal, maximal;
};

#if defined(__aarch64__) && defined(__ARM_NEON)
inline std::uint16_t NeonMoveMask16(uint8x16_t v) {
  static constexpr Byte kBits[8] = {1, 2, 4, 8, 16, 32, 64, 128};
  const uint8x8_t w = vld1_u8(kBits);
  const std::uint16_t lo = vaddv_u8(vand_u8(vget_low_u8(v), w));
  const std::uint16_t hi = vaddv_u8(vand_u8(vget_high_u8(v), w));
  return lo | static_cast<std::uint16_t>(hi << 8);
}
#endif

#if !defined(__AVX512BW__) && (defined(__AVX2__) || defined(__SSE2__) || \
                               (defined(__aarch64__) && defined(__ARM_NEON)))
struct ByteLanes {
#if defined(__AVX2__)
  __m256i value;
  static ByteLanes Load(const Byte* data) {
    return {_mm256_loadu_si256(reinterpret_cast<const __m256i*>(data))};
  }
  static ByteLanes Broadcast(Byte b) { return {_mm256_set1_epi8(b)}; }
  ByteLanes equal(ByteLanes b) const {
    return {_mm256_cmpeq_epi8(value, b.value)};
  }
  ByteLanes at_most(ByteLanes b) const {
    return equal({_mm256_min_epu8(value, b.value)});
  }
  Mask mask() const { return unsigned(_mm256_movemask_epi8(value)); }
#elif defined(__SSE2__)
  __m128i value;
  static ByteLanes Load(const Byte* data) {
    return {_mm_loadu_si128(reinterpret_cast<const __m128i*>(data))};
  }
  static ByteLanes Broadcast(Byte b) { return {_mm_set1_epi8(b)}; }
  ByteLanes equal(ByteLanes b) const {
    return {_mm_cmpeq_epi8(value, b.value)};
  }
  ByteLanes at_most(ByteLanes b) const {
    return equal({_mm_min_epu8(value, b.value)});
  }
  Mask mask() const { return unsigned(_mm_movemask_epi8(value)); }
#else
  uint8x16_t value;
  static ByteLanes Load(const Byte* data) { return {vld1q_u8(data)}; }
  static ByteLanes Broadcast(Byte b) { return {vdupq_n_u8(b)}; }
  ByteLanes equal(ByteLanes b) const { return {vceqq_u8(value, b.value)}; }
  ByteLanes at_most(ByteLanes b) const { return {vcleq_u8(value, b.value)}; }
  Mask mask() const { return NeonMoveMask16(value); }
#endif
};
#endif

inline Comparison Compare(const Byte* data, Byte cut) {
#if defined(__AVX512BW__)
  auto x = _mm512_loadu_si512(data);
  auto y = _mm512_set1_epi8(cut);
  return {_mm512_cmpgt_epu8_mask(x, y), _mm512_cmpeq_epi8_mask(x, y),
          _mm512_cmpeq_epi8_mask(x, _mm512_set1_epi8(-1))};
#elif defined(__aarch64__) && defined(__ARM_NEON)
  const uint8x16_t x = vld1q_u8(data);
  const uint8x16_t y = vdupq_n_u8(cut);
  return {NeonMoveMask16(vcgtq_u8(x, y)), NeonMoveMask16(vceqq_u8(x, y)),
          NeonMoveMask16(vceqq_u8(x, vdupq_n_u8(255)))};
#elif defined(__AVX2__) || defined(__SSE2__)
  auto x = ByteLanes::Load(data);
  auto y = ByteLanes::Broadcast(cut);
  return {((Mask{1} << lanes) - 1) ^ x.at_most(y).mask(), x.equal(y).mask(),
          x.equal(ByteLanes::Broadcast(255)).mask()};
#else
  Comparison c{};
  for (unsigned i = 0; i < lanes; ++i) {
    c.greater |= Mask(data[i] > cut) << i;
    c.equal |= Mask(data[i] == cut) << i;
    c.maximal |= Mask(data[i] == 255) << i;
  }
  return c;
#endif
}

// One local exit ID per sample, in the same lane order as Compare.
struct ExitIds {
#if defined(__AVX512BW__)
  __m512i ids;

  static ExitIds Broadcast(Byte e) { return {_mm512_set1_epi8(e)}; }

  static ExitIds Blend(Mask right, ExitIds a, ExitIds b) {
    return {_mm512_mask_blend_epi8(right, a.ids, b.ids)};
  }

  Mask matches(Byte e) const {
    return _mm512_cmpeq_epi8_mask(ids, _mm512_set1_epi8(e));
  }
#elif defined(__AVX2__)
  __m256i ids;

  static ExitIds Broadcast(Byte e) { return {_mm256_set1_epi8(e)}; }

  static ExitIds Blend(Mask right, ExitIds a, ExitIds b) {
    // Replicate each mask byte over its eight lanes, then test one bit each.
    auto bytes = _mm256_shuffle_epi8(
        _mm256_set1_epi32(int(right)),
        _mm256_set_epi64x(0x0303030303030303, 0x0202020202020202,
                          0x0101010101010101, 0));
    auto bits = _mm256_set1_epi64x(0x8040201008040201ULL);
    auto select = _mm256_cmpeq_epi8(_mm256_and_si256(bytes, bits), bits);
    return {_mm256_blendv_epi8(a.ids, b.ids, select)};
  }

  Mask matches(Byte e) const {
    return unsigned(
        _mm256_movemask_epi8(_mm256_cmpeq_epi8(ids, _mm256_set1_epi8(e))));
  }
#elif defined(__SSE2__)
  __m128i ids;

  static ExitIds Broadcast(Byte e) { return {_mm_set1_epi8(e)}; }

  static ExitIds Blend(Mask right, ExitIds a, ExitIds b) {
    // Duplicate each of the low two bytes into eight consecutive lanes.
    auto bytes = _mm_cvtsi32_si128(int(right & 0xffff));
    bytes = _mm_unpacklo_epi8(bytes, bytes);
    bytes = _mm_unpacklo_epi8(bytes, bytes);
    bytes = _mm_unpacklo_epi8(bytes, bytes);
    auto bits = _mm_set1_epi64x(0x8040201008040201ULL);
    auto select = _mm_cmpeq_epi8(_mm_and_si128(bytes, bits), bits);
    return {_mm_or_si128(_mm_andnot_si128(select, a.ids),
                         _mm_and_si128(select, b.ids))};
  }

  Mask matches(Byte e) const {
    return unsigned(_mm_movemask_epi8(_mm_cmpeq_epi8(ids, _mm_set1_epi8(e))));
  }
#elif defined(__aarch64__) && defined(__ARM_NEON)
  uint8x16_t ids;

  static ExitIds Broadcast(Byte e) { return {vdupq_n_u8(e)}; }

  static ExitIds Blend(Mask right, ExitIds a, ExitIds b) {
    const uint8x16_t bytes =
        vcombine_u8(vdup_n_u8(static_cast<Byte>(right & 0xff)),
                    vdup_n_u8(static_cast<Byte>((right >> 8) & 0xff)));
    static constexpr Byte kBits[16] = {1, 2, 4, 8, 16, 32, 64, 128,
                                       1, 2, 4, 8, 16, 32, 64, 128};
    const uint8x16_t select = vtstq_u8(bytes, vld1q_u8(kBits));
    return {vbslq_u8(select, b.ids, a.ids)};
  }

  Mask matches(Byte e) const {
    return NeonMoveMask16(vceqq_u8(ids, vdupq_n_u8(e)));
  }
#else
  std::array<Byte, lanes> ids;

  static ExitIds Broadcast(Byte e) {
    ExitIds result;
    result.ids.fill(e);
    return result;
  }

  static ExitIds Blend(Mask right, ExitIds a, ExitIds b) {
    for (unsigned i = 0; i < lanes; ++i) {
      if (right & (Mask{1} << i)) {
        a.ids[i] = b.ids[i];
      }
    }
    return a;
  }

  Mask matches(Byte e) const { return Compare(ids.data(), e).equal; }
#endif
};

struct Predicate {
  std::uint32_t plane;
  Byte digits;
  bool categorical, nan_right;
  Mask key;  // Bitmap root or numeric cut rank.

  Byte cut(unsigned i) const { return key >> (8 * (digits - 1 - i)); }

  bool contains(const Plane* x, unsigned row, const Bitmap* pool) const {
    auto node = key;
    for (unsigned i = 0;; ++i) {
      const auto& map = pool[node];
      unsigned b = x[i][row];
      Mask bit = Mask{1} << (b % 64);
      auto word = map.bits[b / 64];
      if (!(word & bit)) {
        return false;
      }
      if (i + 1 == digits) {
        return true;
      }
      node = map.base + std::popcount(word & (bit - 1));
      for (unsigned j = 0; j < b / 64; ++j) {
        node += std::popcount(map.bits[j]);
      }
    }
  }

  bool right(const Plane* bins, unsigned row, const Bitmap* pool) const {
    auto x = bins + plane;
    if (categorical) {
      return !contains(x, row, pool);
    }
    bool missing = true, greater = false, equal = true;
    for (unsigned i = 0; i < digits; ++i) {
      Byte b = x[i][row];
      greater |= equal && b > cut(i);
      equal &= b == cut(i);
      missing &= b == 255;
    }
    return missing ? nan_right : greater;
  }

  Mask rights(const Plane* bins, Mask live, const Bitmap* pool) const {
    auto x = bins + plane;
    if (categorical) {
      Mask result = 0;
      while (live) {
        unsigned i = std::countr_zero(live);
        result |= Mask(!contains(x, i, pool)) << i;
        live &= live - 1;
      }
      return result;
    }
#if !defined(__AVX512BW__) && (defined(__AVX2__) || defined(__SSE2__) || \
                               (defined(__aarch64__) && defined(__ARM_NEON)))
    if (!digits) {
      return 0;
    }
    // Fold from the least significant byte. A smaller prefix wins outright;
    // an equal prefix keeps the suffix result. All-ones ranks denote NaN.
    auto bytes = ByteLanes::Load(x[digits - 1].data());
    auto left = bytes.at_most(ByteLanes::Broadcast(Byte(key)));
    auto common = bytes;
    for (unsigned i = 1; i < digits; ++i) {
      bytes = ByteLanes::Load(x[digits - 1 - i].data());
      auto y = ByteLanes::Broadcast(Byte(key >> (8 * i)));
      left.value =
          bytes.at_most(y).value & (~bytes.equal(y).value | left.value);
      common.value &= bytes.value;
    }
    if (!nan_right) {
      left.value |= common.equal(ByteLanes::Broadcast(255)).value;
    }
    return live & ~left.mask() & ((Mask{1} << lanes) - 1);
#else
    Mask equal = live, missing = live, greater = 0;
    for (unsigned i = 0; i < digits; ++i) {
      auto c = Compare(x[i].data(), cut(i));
      greater |= equal & c.greater;
      equal &= c.equal;
      missing &= c.maximal;
    }
    return nan_right ? greater : greater & ~missing;
#endif
  }
};

}  // namespace pixie::decision_tree::detail::cohort
