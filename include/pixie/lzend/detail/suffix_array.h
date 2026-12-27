#pragma once

/** @file suffix_array.h @brief Construction helpers for the simple parser. */

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <span>
#include <type_traits>
#include <vector>

/// @cond PIXIE_LZEND_INTERNAL
namespace pixie::lzend_detail {

namespace internal {

/** @brief SA-IS over an integer alphabet `[0, alphabet_max]`. */
inline std::vector<std::size_t> sais(std::span<const std::size_t> text,
                                     std::size_t alphabet_max) {
  const std::size_t size = text.size();
  if (size < 2) {
    std::vector<std::size_t> suffixes(size);
    std::iota(suffixes.begin(), suffixes.end(), 0);
    return suffixes;
  }
  if (size == 2) {
    return text[0] < text[1] ? std::vector<std::size_t>{0, 1}
                             : std::vector<std::size_t>{1, 0};
  }

  const std::size_t invalid = size;
  std::vector<std::size_t> suffixes(size, invalid);
  std::vector<bool> is_s_type(size);
  for (std::size_t position = size - 1; position-- > 0;) {
    is_s_type[position] = text[position] == text[position + 1]
                              ? is_s_type[position + 1]
                              : text[position] < text[position + 1];
  }

  std::vector<std::size_t> l_buckets(alphabet_max + 1);
  std::vector<std::size_t> s_buckets(alphabet_max + 1);
  for (std::size_t position = 0; position < size; ++position) {
    if (is_s_type[position]) {
      ++l_buckets[text[position] + 1];
    } else {
      ++s_buckets[text[position]];
    }
  }
  for (std::size_t symbol = 0; symbol <= alphabet_max; ++symbol) {
    s_buckets[symbol] += l_buckets[symbol];
    if (symbol < alphabet_max) {
      l_buckets[symbol + 1] += s_buckets[symbol];
    }
  }

  const auto induce = [&](std::span<const std::size_t> lms_order) {
    std::fill(suffixes.begin(), suffixes.end(), invalid);
    std::vector<std::size_t> offsets = s_buckets;
    for (const std::size_t position : lms_order) {
      if (position < size) {
        suffixes[offsets[text[position]]++] = position;
      }
    }

    offsets = l_buckets;
    suffixes[offsets[text.back()]++] = size - 1;
    for (std::size_t order = 0; order < size; ++order) {
      const std::size_t position = suffixes[order];
      if (position != invalid && position >= 1 && !is_s_type[position - 1]) {
        suffixes[offsets[text[position - 1]]++] = position - 1;
      }
    }

    offsets = l_buckets;
    for (std::size_t order = size; order-- > 0;) {
      const std::size_t position = suffixes[order];
      if (position != invalid && position >= 1 && is_s_type[position - 1]) {
        suffixes[--offsets[text[position - 1] + 1]] = position - 1;
      }
    }
  };

  std::vector<std::size_t> lms_names(size + 1, invalid);
  std::vector<std::size_t> lms_positions;
  for (std::size_t position = 1; position < size; ++position) {
    if (!is_s_type[position - 1] && is_s_type[position]) {
      lms_names[position] = lms_positions.size();
      lms_positions.push_back(position);
    }
  }
  induce(lms_positions);

  if (!lms_positions.empty()) {
    std::vector<std::size_t> sorted_lms;
    sorted_lms.reserve(lms_positions.size());
    for (const std::size_t suffix : suffixes) {
      if (suffix != invalid && lms_names[suffix] != invalid) {
        sorted_lms.push_back(suffix);
      }
    }

    std::vector<std::size_t> reduced(lms_positions.size());
    std::size_t reduced_alphabet_max = 0;
    reduced[lms_names[sorted_lms.front()]] = 0;
    for (std::size_t order = 1; order < sorted_lms.size(); ++order) {
      std::size_t previous = sorted_lms[order - 1];
      std::size_t current = sorted_lms[order];
      const std::size_t previous_name = lms_names[previous];
      const std::size_t current_name = lms_names[current];
      const std::size_t previous_end = previous_name + 1 < lms_positions.size()
                                           ? lms_positions[previous_name + 1]
                                           : size;
      const std::size_t current_end = current_name + 1 < lms_positions.size()
                                          ? lms_positions[current_name + 1]
                                          : size;
      bool equal = previous_end - previous == current_end - current;
      while (equal && previous < previous_end) {
        if (text[previous] != text[current] ||
            is_s_type[previous] != is_s_type[current]) {
          equal = false;
          break;
        }
        ++previous;
        ++current;
      }
      if (!equal) {
        ++reduced_alphabet_max;
      }
      reduced[current_name] = reduced_alphabet_max;
    }

    const std::vector<std::size_t> reduced_suffixes =
        sais(reduced, reduced_alphabet_max);
    for (std::size_t order = 0; order < sorted_lms.size(); ++order) {
      sorted_lms[order] = lms_positions[reduced_suffixes[order]];
    }
    induce(sorted_lms);
  }
  return suffixes;
}

}  // namespace internal

/**
 * @brief Build a suffix array with SA-IS induced sorting.
 * @details Byte alphabets take `O(n)` time and `O(n)` working space. Wider
 * alphabets are coordinate-compressed first, adding `O(n log n)` time.
 */
template <class Symbol>
std::vector<std::size_t> build_suffix_array(std::span<const Symbol> text) {
  std::vector<std::size_t> encoded(text.size());
  std::size_t alphabet_max = 0;
  if constexpr (sizeof(Symbol) == 1 && std::is_integral_v<Symbol>) {
    alphabet_max = std::numeric_limits<std::make_unsigned_t<Symbol>>::max();
    for (std::size_t position = 0; position < text.size(); ++position) {
      encoded[position] =
          static_cast<std::make_unsigned_t<Symbol>>(text[position]);
    }
  } else {
    std::vector<Symbol> alphabet(text.begin(), text.end());
    std::sort(alphabet.begin(), alphabet.end());
    alphabet.erase(std::unique(alphabet.begin(), alphabet.end()),
                   alphabet.end());
    alphabet_max = alphabet.empty() ? 0 : alphabet.size() - 1;
    for (std::size_t position = 0; position < text.size(); ++position) {
      encoded[position] = static_cast<std::size_t>(
          std::lower_bound(alphabet.begin(), alphabet.end(), text[position]) -
          alphabet.begin());
    }
  }
  return internal::sais(encoded, alphabet_max);
}

/** @brief Build the adjacent LCP array with Kasai's linear-time algorithm. */
template <class Symbol>
std::vector<std::size_t> build_lcp_array(
    std::span<const Symbol> text,
    std::span<const std::size_t> suffix_array) {
  const std::size_t size = text.size();
  std::vector<std::size_t> inverse(size);
  for (std::size_t rank = 0; rank < size; ++rank) {
    inverse[suffix_array[rank]] = rank;
  }

  std::vector<std::size_t> lcp(size);
  std::size_t common = 0;
  for (std::size_t suffix = 0; suffix < size; ++suffix) {
    const std::size_t rank = inverse[suffix];
    if (rank == 0) {
      common = 0;
      continue;
    }
    const std::size_t previous = suffix_array[rank - 1];
    while (suffix + common < size && previous + common < size &&
           text[suffix + common] == text[previous + common]) {
      ++common;
    }
    lcp[rank] = common;
    if (common != 0) {
      --common;
    }
  }
  return lcp;
}

/**
 * @brief Return `A'[i] = ISA_reverse[n-i-1]` from the reversed suffix array.
 */
inline std::vector<std::size_t> build_permuted_inverse(
    std::span<const std::size_t> suffix_array) {
  const std::size_t size = suffix_array.size();
  std::vector<std::size_t> result(size);
  for (std::size_t rank = 0; rank < size; ++rank) {
    result[size - suffix_array[rank] - 1] = rank;
  }
  return result;
}

}  // namespace pixie::lzend_detail
/// @endcond
