#pragma once

#include <pixie/tree/detail/forest256_simd.h>

#include <bit>
#include <cstddef>
#include <optional>

#ifdef __AVX2__
#include <immintrin.h>
#endif

namespace pixie::tree::experimental::forest256_insert {

namespace detail {

/**
 * @brief Insert a bit into an eight-word block using scalar operations.
 * @param words Pointer to eight writable 64-bit words.
 * @param position Bit position in [0, 512), numbered from the low bit.
 * @param bit Value to insert; the last bit of the block is discarded.
 * @pre words points to eight writable words and position is less than 512.
 */
inline void insert_bit_scalar(uint64_t* words,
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

#ifdef __AVX2__
/**
 * @brief Insert a bit into an eight-word block using AVX2 operations.
 * @param words Pointer to eight writable 64-bit words.
 * @param position Bit position in [0, 512), numbered from the low bit.
 * @param bit Value to insert; the last bit of the block is discarded.
 * @pre words points to eight writable words and position is less than 512.
 */
inline void insert_bit_avx2(uint64_t* words,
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

/**
 * @brief Insert a bit using the available scalar or AVX2 implementation.
 * @param words Pointer to eight writable 64-bit words.
 * @param position Bit position in [0, 512), numbered from the low bit.
 * @param bit Value to insert; the last bit of the block is discarded.
 * @pre words points to eight writable words and position is less than 512.
 */
inline void insert_bit(uint64_t* words,
                       std::size_t position,
                       bool bit) noexcept {
#ifdef __AVX2__
  insert_bit_avx2(words, position, bit);
#else
  insert_bit_scalar(words, position, bit);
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
 * @return New leaf's local BFS index, or std::nullopt if the forest is full,
 * the counts or positions are invalid, or the encoding is inconsistent.
 *
 * A failed insertion leaves the forest and count unchanged. After a successful
 * insertion, existing BFS indices may change.
 */
[[nodiscard]] inline std::optional<std::size_t> insert_leaf_scalar(
    pixie::tree::detail::forest256::LoudsForest256& forest,
    std::size_t& count,
    std::size_t root_count,
    std::size_t parent,
    std::size_t child_rank) noexcept {
  if (count == 256) {
    return std::nullopt;
  }
  if (count == 0 || count > 256 || root_count == 0 || root_count > count) {
    return std::nullopt;
  }
  if (parent >= count) {
    return std::nullopt;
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
      return std::nullopt;
    }

    if (zeros == parent + 1) {
      group_start = position + 1;
      inserted_index = ones + child_rank;
    }

    if (zeros == parent + 2) {
      if (child_rank > position - group_start) {
        return std::nullopt;
      }

      one_position = group_start + child_rank;
    }

    if (one_position != kNotFound && zeros == inserted_index + 1) {
      zero_position = position + 1;
      break;
    }
  }

  if (one_position == kNotFound || zero_position == kNotFound) {
    return std::nullopt;
  }

  detail::insert_bit(forest.words, zero_position, /* ')' == 0 == */ false);
  detail::insert_bit(forest.words, one_position, /* '(' == 1 == */ true);
  ++count;
  return inserted_index;
}

/**
 * @brief Insert a leaf by locating LOUDS delimiters with select-zero.
 *
 * Uses the same inputs and result as insert_leaf_scalar. Invalid input returns
 * std::nullopt without changing the forest or count.
 */
[[nodiscard]] inline std::optional<std::size_t> insert_leaf_select0(
    pixie::tree::detail::forest256::LoudsForest256& forest,
    std::size_t& count,
    std::size_t root_count,
    std::size_t parent,
    std::size_t child_rank) noexcept {
  if (count == 256) {
    return std::nullopt;
  }
  if (count == 0 || count > 256 || root_count == 0 || root_count > count) {
    return std::nullopt;
  }
  if (parent >= count) {
    return std::nullopt;
  }

  const std::size_t root_end = ::select0_512(forest.words, 0);
  if (root_end != root_count) {
    return std::nullopt;
  }

  const std::size_t previous_end = ::select0_512(forest.words, parent);
  const std::size_t parent_end = ::select0_512(forest.words, parent + 1);
  if (previous_end > 2 * count || parent_end > 2 * count) {
    return std::nullopt;
  }
  const std::size_t group_start = previous_end + 1;
  if (child_rank > parent_end - group_start) {
    return std::nullopt;
  }

  const std::size_t inserted_index = group_start - (parent + 1) + child_rank;
  const std::size_t preceding_end = ::select0_512(forest.words, inserted_index);
  if (preceding_end > 2 * count) {
    return std::nullopt;
  }

  detail::insert_bit(forest.words, preceding_end + 1, /* ')' == 0 == */ false);
  detail::insert_bit(forest.words, group_start + child_rank, /* '(' == 1 == */ true);
  ++count;
  return inserted_index;
}

}  // namespace pixie::tree::experimental::forest256_insert
