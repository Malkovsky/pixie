#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <span>
#include <type_traits>
#include <utility>
#include <vector>

#if defined(__AVX2__)
#include <immintrin.h>
#endif

#include "pixie/decision_tree.h"

namespace pixie::decision_tree::detail {

// State s>0 leaves exactly s connected splits open for the parent tile.
// State 0 closes that tile and charges its root. Each child either cuts the
// edge (0) or contributes its own open component. These choices exhaust all
// connected partitions and the two remaining subproblems are independent.
template <unsigned K, class T>
auto partition_tiles(std::span<const NumericSplit<T>> splits,
                     std::span<const std::uint32_t> weights) {
  // At most INT32_MAX charges of at most UINT32_MAX each.
  using Cost = std::pair<std::uint64_t, std::uint32_t>;
  struct State {
    std::array<Cost, K + 1> cost{};
    std::uint32_t leaves = 1;
  };
  // Entry 0 gives the optimal closed tile's size. Other entries give
  // the number of splits taken on the left (right = size - 1 - left).
  std::vector<std::array<std::uint8_t, K + 1>> choices(splits.size());
  std::vector<State> states(splits.size());
  const State leaf;
  std::vector<std::int32_t> order{0};
  order.reserve(splits.size());
  for (std::size_t i = 0; i < order.size(); ++i) {
    const auto& split = splits[order[i]];
    for (auto child : {split.left, split.right}) {
      if (child >= 0) {
        order.push_back(child);
      }
    }
  }
  for (auto it = order.rbegin(); it != order.rend(); ++it) {
    const auto node = *it;
    const auto& split = splits[node];
    const auto& left = split.left < 0 ? leaf : states[split.left];
    const auto& right = split.right < 0 ? leaf : states[split.right];
    auto& state = states[node];
    auto& choice = choices[node];
    state.leaves = left.leaves + right.leaves;
    for (unsigned s = 1; s <= K && s < state.leaves; ++s) {
      const unsigned first = s > right.leaves ? s - right.leaves : 0;
      for (unsigned l = first; l < s && l < left.leaves; ++l) {
        const auto a = left.cost[l];
        const auto b = right.cost[s - 1 - l];
        const Cost cost{a.first + b.first, a.second + b.second};
        if (l == first || cost < state.cost[s]) {
          state.cost[s] = cost;
          choice[s] = l;
        }
      }
      if (s == 1 || state.cost[s] <= state.cost[0]) {
        state.cost[0] = state.cost[s];
        choice[0] = s;
      }
    }
    state.cost[0].first += weights.empty() ? state.leaves : weights[node];
    ++state.cost[0].second;
  }
  return std::pair{std::move(choices), states[0].cost[0].second};
}

// Inorder split i separates exits i and i+1. A right decision eliminates
// its left subtree [begin,i]. The first surviving exit is the answer: every
// earlier exit diverges from the actual path at some such right turn.
template <unsigned K>
struct ExitIntervals {
  using Packed = std::conditional_t<K == 7, std::uint32_t, std::uint64_t>;
  Packed bounds = 0;

  void set(unsigned i, unsigned begin) noexcept {
    bounds |= Packed(K - begin) << (4 * i);
  }

  unsigned match(unsigned right) const noexcept {
#if defined(__AVX2__)
    // Unpack complemented starts. A suffix maximum gives K - earliest
    // start among active intervals ending at or after each exit j.
    const auto packed = _mm_cvtsi64_si128(bounds);
    const auto starts =
        _mm_and_si128(_mm_unpacklo_epi8(packed, _mm_srli_epi16(packed, 4)),
                      _mm_set1_epi8(15));
#if defined(__AVX512BW__) && defined(__AVX512VL__)
    auto x = _mm_maskz_mov_epi8(right, starts);
#else
    const auto bits = _mm_shuffle_epi8(_mm_set1_epi16(right),
                                       _mm_set_epi64x(0x0101010101010101, 0));
    const auto off = _mm_cmpeq_epi8(
        _mm_and_si128(bits, _mm_set1_epi64x(0x8040201008040201ull)),
        _mm_setzero_si128());
    auto x = _mm_andnot_si128(off, starts);
#endif
    x = _mm_max_epu8(x, _mm_srli_si128(x, 1));
    x = _mm_max_epu8(x, _mm_srli_si128(x, 2));
    x = _mm_max_epu8(x, _mm_srli_si128(x, 4));
    if constexpr (K == 15) {
      x = _mm_max_epu8(x, _mm_srli_si128(x, 8));
    }
    const auto j =
        _mm_setr_epi8(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
    const unsigned alive = _mm_movemask_epi8(_mm_cmpgt_epi8(
                               _mm_sub_epi8(_mm_set1_epi8(K), j), x)) |
                           (1u << K);
#else
    unsigned alive = (2u << K) - 1;
    for (unsigned i = 0; i < K; ++i) {
      const unsigned start = K - ((bounds >> (4 * i)) & 15);
      if ((right >> i) & 1) {
        alive &= ~(((2u << i) - 1) & (~0u << start));
      }
    }
#endif
    return alive & -alive;
  }
};

// Expanded ternary path matches. Unused exits require a bit outside their
// (empty) relevant mask, so they can never match.
template <unsigned K>
struct ExitPaths {
  using Mask = std::conditional_t<K == 7, std::uint8_t, std::uint16_t>;
  std::array<Mask, K + 1> relevant{};
  std::array<Mask, K + 1> required{};

  unsigned match(unsigned right) const noexcept {
#if defined(__AVX2__)
    if constexpr (K == 7) {
      const auto mask =
          _mm_loadl_epi64(reinterpret_cast<const __m128i*>(relevant.data()));
      const auto value =
          _mm_loadl_epi64(reinterpret_cast<const __m128i*>(required.data()));
      return _mm_movemask_epi8(_mm_cmpeq_epi8(
                 _mm_and_si128(_mm_set1_epi8(right), mask), value)) &
             255u;
    } else {
      const auto mask =
          _mm256_loadu_si256(reinterpret_cast<const __m256i*>(relevant.data()));
      const auto value =
          _mm256_loadu_si256(reinterpret_cast<const __m256i*>(required.data()));
      const auto bits = _mm256_and_si256(_mm256_set1_epi16(right), mask);
#if defined(__AVX512BW__) && defined(__AVX512VL__)
      return _mm256_cmpeq_epi16_mask(bits, value);
#else
      const auto hits = _mm256_cmpeq_epi16(bits, value);
      return _mm_movemask_epi8(_mm_packs_epi16(
          _mm256_castsi256_si128(hits), _mm256_extracti128_si256(hits, 1)));
#endif
    }
#else
    for (unsigned i = 0; i <= K; ++i) {
      if ((right & relevant[i]) == required[i]) {
        return 1u << i;
      }
    }
    return 0;
#endif
  }
};

// Rank ordered shapes by split count, left size, left rank and right rank.
// Within a size, each pair of subtree shapes occurs exactly once.
struct SharedPaths {
  static constexpr unsigned counts[] = {1, 1, 2, 5, 14, 42, 132, 429};
  static constexpr unsigned offsets[] = {0, 0, 1, 3, 8, 22, 64, 196};
  static constexpr unsigned rank(unsigned size,
                                 unsigned left,
                                 unsigned a,
                                 unsigned b) noexcept {
    unsigned index = a * counts[size - 1 - left] + b;
    for (unsigned i = 0; i < left; ++i) {
      index += counts[i] * counts[size - 1 - i];
    }
    return index;
  }

  std::uint16_t id;

  // Compose each TCAM from smaller ones. Inorder puts the root after
  // the left subtree and shifts all right subtree lanes by left + 1.
  static constexpr auto table = [] {
    std::array<ExitPaths<7>, offsets[7] + counts[7]> paths{};
    unsigned next = 0;
    const ExitPaths<7> empty{};
    for (unsigned n = 1; n <= 7; ++n) {
      for (unsigned l = 0; l < n; ++l) {
        const unsigned r = n - 1 - l;
        const unsigned root = 1u << l;
        for (unsigned a = 0; a < counts[l]; ++a) {
          const auto& left = l ? paths[offsets[l] + a] : empty;
          for (unsigned b = 0; b < counts[r]; ++b) {
            const auto& right = r ? paths[offsets[r] + b] : empty;
            auto& out = paths[next++];
            out.required.fill(1);
            for (unsigned i = 0; i <= l; ++i) {
              out.relevant[i] = root | left.relevant[i];
              out.required[i] = left.required[i];
            }
            for (unsigned i = 0; i <= r; ++i) {
              out.relevant[l + 1 + i] = root | (right.relevant[i] << (l + 1));
              out.required[l + 1 + i] = root | (right.required[i] << (l + 1));
            }
          }
        }
      }
    }
    return paths;
  }();

  unsigned match(unsigned right) const noexcept {
    return table[id].match(right);
  }
};

}  // namespace pixie::decision_tree::detail
