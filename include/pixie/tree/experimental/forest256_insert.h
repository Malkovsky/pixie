#pragma once

#include <pixie/tree/detail/forest256_simd.h>

#include <bit>
#include <cstddef>
#include <optional>
#include <stdexcept>

#ifdef PIXIE_AVX2_SUPPORT
#include <immintrin.h>
#endif

namespace pixie::tree::experimental::forest256_insert {

namespace detail {

// inserting 0/1 bit into uint64_t[8]

inline void insert_bit_scalar(uint64_t words[8],
                              std::size_t position,
                              bool bit) noexcept {
  const unsigned word = position >> 6;
  const unsigned offset = position & 63;

  for (std::size_t i = 7; i > word; --i) {
    words[i] = (words[i] << 1) | (words[i - 1] >> 63);
  }

  const uint64_t lower_mask = (offset == 0) ? 0 : (uint64_t{1} << offset) - 1;
  const uint64_t prefix = words[word] & lower_mask;
  const uint64_t suffix = words[word] & ~lower_mask;
  words[word] = prefix | (suffix << 1) | (static_cast<uint64_t>(bit) << offset);
}

#ifdef PIXIE_AVX2_SUPPORT
inline void insert_bit_avx2_codex(uint64_t words[8],
                            std::size_t position,
                            bool bit) noexcept {
  const std::size_t word = position >> 6;
  const unsigned offset = position & 63;
  const uint64_t original = words[word];

  const __m256i lo =
      _mm256_loadu_si256(reinterpret_cast<const __m256i*>(words));
  const __m256i hi =
      _mm256_loadu_si256(reinterpret_cast<const __m256i*>(words + 4));
  const __m256i lo_previous =
      _mm256_permute4x64_epi64(lo, _MM_SHUFFLE(2, 1, 0, 0));
  const __m256i hi_previous =
      _mm256_loadu_si256(reinterpret_cast<const __m256i*>(words + 3));

  const __m256i shifted_lo = _mm256_or_si256(
      _mm256_slli_epi64(lo, 1), _mm256_srli_epi64(lo_previous, 63));
  const __m256i shifted_hi = _mm256_or_si256(
      _mm256_slli_epi64(hi, 1), _mm256_srli_epi64(hi_previous, 63));
  const __m256i target = _mm256_set1_epi64x(static_cast<long long>(word));
  const __m256i lo_mask =
      _mm256_cmpgt_epi64(_mm256_setr_epi64x(0, 1, 2, 3), target);
  const __m256i hi_mask =
      _mm256_cmpgt_epi64(_mm256_setr_epi64x(4, 5, 6, 7), target);

  _mm256_storeu_si256(reinterpret_cast<__m256i*>(words),
                      _mm256_blendv_epi8(lo, shifted_lo, lo_mask));
  _mm256_storeu_si256(reinterpret_cast<__m256i*>(words + 4),
                      _mm256_blendv_epi8(hi, shifted_hi, hi_mask));

  const uint64_t lower_mask = (offset == 0) ? 0 : (uint64_t{1} << offset) - 1;
  words[word] = (original & lower_mask) | ((original & ~lower_mask) << 1) |
                (static_cast<uint64_t>(bit) << offset);
}
#endif

inline void insert_bit(uint64_t words[8],
                       std::size_t position,
                       bool bit) noexcept {
#ifdef PIXIE_AVX2_SUPPORT
  insert_bit_avx2_codex(words, position, bit);
#else
  insert_bit_scalar(words, position, bit);
#endif
}

// select0(512bits, rank)

inline std::size_t select_zero_scalar(const uint64_t words[8],
                                      std::size_t rank) noexcept {
  constexpr std::size_t kNotFound = 512;
  if (rank == 0) {
    return kNotFound;
  }

  unsigned i;
  for (i = 0; i < 8; ++i) {
    unsigned popcount_zeros = 64 - std::popcount(words[i]);
    if (rank <= popcount_zeros) {
      break;
    }
    rank -= popcount_zeros;
  }

  if (i == 8) {
    return kNotFound;
  }

  for (unsigned b = 0; b < 64; ++b) {
    unsigned bit = (words[i] >> b) & 1u;
    if (bit) {
      continue; // we need 0
    }
    if (rank == 1) {
      return 64 * i + b;
    }
    --rank;
  }

  return kNotFound;
}

#ifdef PIXIE_AVX2_SUPPORT
inline std::size_t select_zero_avx2_codex(const uint64_t words[8],
                                    std::size_t rank) noexcept {
  constexpr std::size_t kNotFound = 512;
  if (rank == 0) {
    return kNotFound;
  }

  const __m256i nibble_mask = _mm256_set1_epi8(0x0F);
  const __m256i nibble_popcount =
      _mm256_setr_epi8(0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4, 0, 1, 1,
                       2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4);
  const __m256i eight = _mm256_set1_epi8(8);
  const __m256i zero = _mm256_setzero_si256();

  for (std::size_t block = 0; block < 2; ++block) {
    const __m256i bits =
        _mm256_loadu_si256(reinterpret_cast<const __m256i*>(words + 4 * block));
    const __m256i low_nibbles = _mm256_and_si256(bits, nibble_mask);
    const __m256i high_nibbles =
        _mm256_and_si256(_mm256_srli_epi16(bits, 4), nibble_mask);
    const __m256i ones_per_byte =
        _mm256_add_epi8(_mm256_shuffle_epi8(nibble_popcount, low_nibbles),
                        _mm256_shuffle_epi8(nibble_popcount, high_nibbles));
    const __m256i zeros_per_word =
        _mm256_sad_epu8(_mm256_sub_epi8(eight, ones_per_byte), zero);

    alignas(32) uint64_t counts[4];
    _mm256_store_si256(reinterpret_cast<__m256i*>(counts), zeros_per_word);
    for (std::size_t lane = 0; lane < 4; ++lane) {
      if (rank > counts[lane]) {
        rank -= counts[lane];
        continue;
      }

      uint64_t remaining = ~words[4 * block + lane];
      for (std::size_t i = 1; i < rank; ++i) {
        remaining &= remaining - 1;
      }
      return 256 * block + 64 * lane + std::countr_zero(remaining);
    }
  }
  return kNotFound;
}
#endif

inline std::size_t select_zero(const uint64_t words[8],
                        std::size_t rank) noexcept {
#ifdef PIXIE_AVX2_SUPPORT
  return select_zero_avx2_codex(words, rank);
#else
  return select_zero_scalar(words, rank);
#endif
}

}  // namespace detail

/**
 * @brief Insert a leaf into one LOUDS forest of at most 256 nodes.
 *
 * @param forest Encoded forest to update.
 * @param count Number of nodes; incremented after a successful insertion.
 * @param root_count Number of roots, unchanged by insertion.
 * @param parent Local BFS index of the new leaf's parent.
 * @param child_rank Zero-based position among the parent's children, from zero
 * through its current degree.
 * @return New leaf's local BFS index, or std::nullopt when the forest is full.
 * @throws std::invalid_argument If the counts are invalid, the root count does
 * not match the encoding, or a required delimiter is missing.
 * @throws std::out_of_range If the parent or child position is invalid.
 *
 * A full forest must remain unchanged. After a successful insertion, existing
 * BFS indices may change. The caller must provide a valid forest and indices.
 */
[[nodiscard]] inline std::optional<std::size_t> insert_leaf_scalar(
    pixie::tree::detail::forest256::LoudsForest256& forest,
    std::size_t& count,
    std::size_t root_count,
    std::size_t parent,
    std::size_t child_rank) {
  if (count == 256) {
    return std::nullopt;
  }
  if (count == 0 || count > 256 || root_count == 0 || root_count > count) {
    throw std::invalid_argument("invalid Forest256 node or root count");
  }
  if (parent >= count) {
    throw std::out_of_range("Forest256 parent index");
  }

  constexpr std::size_t kNotFound = 512;
  std::size_t group_start = 0;
  std::size_t one_position = kNotFound;
  std::size_t zero_position = kNotFound;
  std::size_t inserted_index = 0;
  std::size_t ones = 0;
  std::size_t zeros = 0;

  for (std::size_t position = 0; position <= 2 * count; ++position) {
    const bool bit = (forest.words[position >> 6] >> (position & 63)) & 1ULL;
    if (bit) {
      ++ones;
      continue;
    }

    ++zeros;
    if (zeros == 1 && ones != root_count) {
      throw std::invalid_argument("Forest256 root count does not match encoding");
    }

    if (zeros == parent + 1) {
      group_start = position + 1;
      inserted_index = ones + child_rank;
    }

    if (zeros == parent + 2) {
      if (child_rank > position - group_start) {
        throw std::out_of_range("Forest256 child position");
      }

      one_position = group_start + child_rank;
    }

    if (one_position != kNotFound && zeros == inserted_index + 1) {
      zero_position = position + 1;
      break;
    }
  }

  if (one_position == kNotFound || zero_position == kNotFound) {
    throw std::invalid_argument("invalid Forest256 LOUDS encoding");
  }

  detail::insert_bit(forest.words, zero_position, /* ')' == 0 == */ false);
  detail::insert_bit(forest.words, one_position, /* '(' == 1 == */ true);
  ++count;
  return inserted_index;
}

/**
 * @brief Insert a leaf by locating LOUDS delimiters with select-zero.
 *
 * Uses the same inputs, result, and error conditions as insert_leaf_scalar.
 */
[[nodiscard]] inline std::optional<std::size_t> insert_leaf_select0(
    pixie::tree::detail::forest256::LoudsForest256& forest,
    std::size_t& count,
    std::size_t root_count,
    std::size_t parent,
    std::size_t child_rank) {
  if (count == 256) {
    return std::nullopt;
  }
  if (count == 0 || count > 256 || root_count == 0 || root_count > count) {
    throw std::invalid_argument("invalid Forest256 node or root count");
  }
  if (parent >= count) {
    throw std::out_of_range("Forest256 parent index");
  }

  const std::size_t root_end = detail::select_zero(forest.words, 1);
  if (root_end != root_count) {
    throw std::invalid_argument("Forest256 root count does not match encoding");
  }

  const std::size_t previous_end = detail::select_zero(forest.words, parent + 1);
  const std::size_t parent_end = detail::select_zero(forest.words, parent + 2);
  if (previous_end > 2 * count || parent_end > 2 * count) {
    throw std::invalid_argument("invalid Forest256 LOUDS encoding");
  }
  const std::size_t group_start = previous_end + 1;
  if (child_rank > parent_end - group_start) {
    throw std::out_of_range("Forest256 child position");
  }

  const std::size_t inserted_index = group_start - (parent + 1) + child_rank;
  const std::size_t preceding_end = detail::select_zero(forest.words, inserted_index + 1);
  if (preceding_end > 2 * count) {
    throw std::invalid_argument("invalid Forest256 LOUDS encoding");
  }

  detail::insert_bit(forest.words, preceding_end + 1, /* ')' == 0 == */ false);
  detail::insert_bit(forest.words, group_start + child_rank, /* '(' == 1 == */ true);
  ++count;
  return inserted_index;
}

}  // namespace pixie::tree::experimental::forest256_insert
