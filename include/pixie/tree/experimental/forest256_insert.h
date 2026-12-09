#pragma once

#include <pixie/tree/detail/forest256_simd.h>

#include <cstddef>
#include <optional>
#include <stdexcept>

#ifdef PIXIE_AVX2_SUPPORT
#include <immintrin.h>
#endif

namespace pixie::tree::experimental::forest256_insert {

namespace detail {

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
// inline void insert_bit_avx2(uint64_t words[8], std::size_t position, bool bit) noexcept {
//   // TODO
//   throw std::logic_error("insert_bit_avx2 not implemented");
// }
#endif

inline void insert_bit(uint64_t words[8],
                       std::size_t position,
                       bool bit) noexcept {
  // Use the scalar path until the AVX2 version is implemented.
  insert_bit_scalar(words, position, bit);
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

  detail::insert_bit_scalar(forest.words, zero_position, /* ')' == 0 == */ false);
  detail::insert_bit_scalar(forest.words, one_position,  /* '(' == 1 == */ true);
  ++count;
  return inserted_index;
}

}  // namespace pixie::tree::experimental::forest256_insert
