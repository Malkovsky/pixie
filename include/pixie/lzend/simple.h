#pragma once

/**
 * @file simple.h
 * @brief Practical self-contained LZ-End construction.
 */

#include <pixie/lzend.h>
#include <pixie/lzend/detail/fixed_universe_map.h>
#include <pixie/lzend/detail/suffix_array.h>
#include <pixie/rmq/hybrid_btree.h>

#include <algorithm>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

namespace pixie {

/**
 * @brief Simple owning implementation of Dinklage's practical LZ-End parser.
 *
 * @details The parser constructs a suffix array and LCP array over the reversed
 * input, indexes LCP minima with `rmq::HybridBTree`, and tracks eligible phrase
 * boundaries in a fixed-universe associative predecessor structure. The suffix
 * array uses SA-IS induced sorting for byte alphabets and the LCP array uses
 * Kasai's algorithm. Parsing performs lazy boundary insertion and discards all
 * construction indexes before returning.
 *
 * For byte alphabets, the suffix-array phase takes `O(n)` time. Predecessor,
 * successor, insertion, and deletion visit `O(log_64 n)` summary levels.
 * Working space is `O(n)`; retained space is `O(z)` phrases and phrase
 * endpoints. Extracting `l` symbols follows the LZ-End source links without
 * reconstructing the complete input and takes `O((l + h) log z)` time with
 * the simple binary-searched endpoint vector, where `h` is the longest phrase.
 * The input is copied only into temporary reversed storage and need not outlive
 * construction.
 *
 * @tparam Symbol Unsigned input symbol type.
 * @tparam Index Unsigned phrase source and length type.
 */
template <LzEndSymbol Symbol, LzEndIndex Index = std::size_t>
class SimpleLzEnd
    : public LzEndBase<SimpleLzEnd<Symbol, Index>, Symbol, Index> {
 public:
  /** @brief Public facade type. */
  using Base = LzEndBase<SimpleLzEnd<Symbol, Index>, Symbol, Index>;

  /** @brief Stored phrase type. */
  using phrase_type = typename Base::phrase_type;

  /** @brief Construct an empty parsing. */
  SimpleLzEnd() = default;

  /**
   * @brief Compute the LZ-End parsing of @p input.
   * @param input Symbols to parse; they are not retained.
   * @param options Construction options including an optional phrase cap.
   * @throws std::length_error if `Index` cannot represent the input length.
   * @throws std::invalid_argument if the maximum phrase length is zero for a
   * nonempty input.
   */
  explicit SimpleLzEnd(std::span<const Symbol> input, LzEndOptions options = {})
      : original_size_(input.size()),
        protects_newlines_(options.protect_newlines) {
    if (input.size() > std::numeric_limits<Index>::max()) {
      throw std::length_error("LZ-End index type is too small for the input");
    }
    if (!input.empty() && options.max_phrase_length == 0) {
      throw std::invalid_argument(
          "LZ-End maximum phrase length must be positive");
    }
    validate_protected_boundaries(input.size(), options.protected_boundaries);
    build(input, options);
  }

  /** @brief Return the number of phrases. */
  std::size_t size_impl() const noexcept { return phrases_.size(); }

  /** @brief Return the represented input length. */
  std::size_t original_size_impl() const noexcept { return original_size_; }

  /** @brief Return whether LF phrase boundaries are permanent. */
  bool protects_newlines_impl() const noexcept { return protects_newlines_; }

  /** @brief Return the line count derived during protected construction. */
  std::size_t line_count_impl() const noexcept { return line_count_; }

  /** @brief Return one valid phrase by value. */
  phrase_type phrase_impl(std::size_t position) const {
    return phrases_[position];
  }

  /** @brief Read one valid text position by following earlier phrase sources.
   */
  Symbol access_impl(std::size_t position) const {
    for (;;) {
      const auto it =
          std::upper_bound(phrase_ends_.begin(), phrase_ends_.end(), position);
      const auto phrase = static_cast<std::size_t>(it - phrase_ends_.begin());
      const auto end = *it;
      const auto& record = phrases_[phrase];
      if (position == end - 1) {
        return record.extension;
      }
      const auto begin = end - record.length;
      position =
          phrase_ends_[record.source] - (record.length - 1) + position - begin;
    }
  }

  /**
   * @brief Extract symbols in the valid half-open range [@p left, @p right).
   * @details Work items write directly to their final output positions while
   * copied segments are redirected to suffixes ending at source boundaries.
   * This is iterative, so a long chain of source phrases does not consume the
   * C++ call stack.
   */
  std::vector<Symbol> extract_impl(std::size_t left, std::size_t right) const {
    std::vector<Symbol> output(right - left);
    if (left == right) {
      return output;
    }

    struct WorkItem {
      std::size_t left;
      std::size_t right;
      std::size_t output_offset;
    };
    std::vector<WorkItem> pending;
    pending.push_back({left, right, 0});

    while (!pending.empty()) {
      WorkItem work = pending.back();
      pending.pop_back();

      while (work.left < work.right) {
        const auto phrase_end_it = std::lower_bound(
            phrase_ends_.begin(), phrase_ends_.end(), work.right);
        if (phrase_end_it == phrase_ends_.end()) {
          throw std::logic_error("LZ-End phrase endpoints are incomplete");
        }

        const std::size_t phrase_index =
            static_cast<std::size_t>(phrase_end_it - phrase_ends_.begin());
        const phrase_type& phrase = phrases_[phrase_index];
        const std::size_t phrase_end = *phrase_end_it;
        const std::size_t phrase_length = phrase.length;
        if (phrase_length == 0 || phrase_length > phrase_end) {
          throw std::logic_error("LZ-End phrase has an invalid length");
        }
        const std::size_t phrase_begin = phrase_end - phrase_length;

        if (work.right == phrase_end) {
          output[work.output_offset + work.right - work.left - 1] =
              phrase.extension;
          --work.right;
          continue;
        }

        if (work.left < phrase_begin) {
          pending.push_back({work.left, phrase_begin, work.output_offset});
          work.output_offset += phrase_begin - work.left;
          work.left = phrase_begin;
        }

        const std::size_t source = phrase.source;
        const std::size_t copied_length = phrase_length - 1;
        if (phrase.source == phrase_type::npos || source >= phrase_index ||
            phrase_ends_[source] < copied_length) {
          throw std::logic_error("LZ-End phrase has an invalid copy source");
        }
        const std::size_t source_begin = phrase_ends_[source] - copied_length;
        work.left = source_begin + work.left - phrase_begin;
        work.right = source_begin + work.right - phrase_begin;
      }
    }
    return output;
  }

  /** @brief Extract a checked line range using protected phrase boundaries. */
  std::vector<Symbol> extract_lines_impl(std::size_t left,
                                         std::size_t right) const {
    const std::size_t first_phrase = phrase_boundary_for_line(left);
    const std::size_t last_phrase = phrase_boundary_for_line(right);
    const std::size_t first_position =
        first_phrase == 0 ? 0 : phrase_ends_[first_phrase - 1];
    const std::size_t last_position =
        last_phrase == 0 ? 0 : phrase_ends_[last_phrase - 1];
    return extract_impl(first_position, last_position);
  }

  /** @brief Return inline bytes plus retained vector capacities. */
  std::size_t memory_usage_bytes_impl() const noexcept {
    return sizeof(*this) + phrases_.capacity() * sizeof(phrase_type) +
           phrase_ends_.capacity() * sizeof(std::size_t);
  }

 private:
  struct Candidate {
    std::size_t lexicographic_position = 0;
    std::size_t source = 0;
    std::size_t length = 0;
    bool exists = false;
  };

  static void validate_protected_boundaries(
      std::size_t input_size,
      std::span<const std::size_t> protected_boundaries) {
    std::size_t previous = 0;
    for (const std::size_t boundary : protected_boundaries) {
      if (boundary == 0 || boundary > input_size || boundary <= previous) {
        throw std::invalid_argument(
            "LZ-End protected boundaries must be strictly increasing and "
            "inside the input");
      }
      previous = boundary;
    }
  }

  std::size_t phrase_boundary_for_line(std::size_t line) const {
    if (line == 0) {
      return 0;
    }
    std::size_t newline_rank = 0;
    for (std::size_t phrase = 0; phrase < phrases_.size(); ++phrase) {
      if (phrases_[phrase].extension == static_cast<Symbol>('\n') &&
          ++newline_rank == line) {
        return phrase + 1;
      }
    }
    return phrases_.size();
  }

  void build(std::span<const Symbol> input, const LzEndOptions& options) {
    if (input.empty()) {
      return;
    }

    std::vector<Symbol> reversed(input.rbegin(), input.rend());
    std::vector<std::size_t> suffix_array =
        lzend_detail::build_suffix_array<Symbol>(reversed);
    std::vector<std::size_t> lcp =
        lzend_detail::build_lcp_array<Symbol>(reversed, suffix_array);
    std::vector<std::size_t> permuted_inverse =
        lzend_detail::build_permuted_inverse(suffix_array);
    suffix_array.clear();
    suffix_array.shrink_to_fit();
    reversed.clear();
    reversed.shrink_to_fit();

    const rmq::HybridBTree<std::size_t> lcp_rmq(lcp);
    lzend_detail::FixedUniverseMap<std::size_t> marked_boundaries(input.size());
    const auto is_protected_boundary = [&](std::size_t boundary) {
      if (boundary == 0 || boundary > input.size()) {
        return false;
      }
      if (options.protect_newlines &&
          input[boundary - 1] == static_cast<Symbol>('\n')) {
        return true;
      }
      return std::binary_search(options.protected_boundaries.begin(),
                                options.protected_boundaries.end(), boundary);
    };

    phrases_.push_back(
        {phrase_type::npos, Index{1}, static_cast<Symbol>(input.front())});

    const auto lcp_between = [&](std::size_t left, std::size_t right) {
      if (left > right) {
        std::swap(left, right);
      }
      if (left == right) {
        return input.size();
      }
      return lcp_rmq.range_min(left + 1, right + 1);
    };

    const auto lexicographically_smaller = [&](std::size_t position) {
      const auto found = marked_boundaries.predecessor(position);
      if (!found.has_value()) {
        return Candidate{};
      }
      return Candidate{found->key, found->value,
                       lcp_between(found->key, position), true};
    };

    const auto lexicographically_greater = [&](std::size_t position) {
      const auto found = marked_boundaries.successor(position);
      if (!found.has_value()) {
        return Candidate{};
      }
      return Candidate{found->key, found->value,
                       lcp_between(position, found->key), true};
    };

    for (std::size_t input_position = 1; input_position < input.size();
         ++input_position) {
      const std::size_t latest = phrases_.size() - 1;
      const std::size_t last_length = phrases_.back().length;
      const std::size_t previous_length =
          latest == 0 ? 0 : phrases_[latest - 1].length;
      const std::size_t merged_length = last_length + previous_length;
      const std::size_t lexicographic_position =
          permuted_inverse[input_position - 1];

      std::size_t extension_source = phrase_type::npos;
      std::size_t merge_source = phrase_type::npos;
      const bool start_after_protected_boundary =
          is_protected_boundary(input_position);
      const std::size_t merge_boundary = input_position - last_length;
      const bool merge_crosses_protected_boundary =
          is_protected_boundary(merge_boundary);

      const auto find_copy_source = [&](const auto& search) {
        Candidate candidate = search(lexicographic_position);
        if (!candidate.exists || candidate.length < last_length) {
          return;
        }
        if (last_length < options.max_phrase_length) {
          extension_source = candidate.source;
        }
        if (latest == 0 || merged_length >= options.max_phrase_length ||
            merge_crosses_protected_boundary) {
          return;
        }
        if (candidate.source == latest - 1) {
          candidate = search(candidate.lexicographic_position);
        }
        if (candidate.exists && candidate.length >= merged_length) {
          merge_source = candidate.source;
        }
      };

      if (!start_after_protected_boundary) {
        find_copy_source(lexicographically_smaller);
        if (extension_source == phrase_type::npos ||
            merge_source == phrase_type::npos) {
          find_copy_source(lexicographically_greater);
        }
      }

      if (merge_source != phrase_type::npos) {
        const std::size_t removed_boundary = input_position - last_length - 1;
        marked_boundaries.erase(permuted_inverse[removed_boundary]);
        phrases_.pop_back();
        phrases_.back() = {static_cast<Index>(merge_source),
                           static_cast<Index>(merged_length + 1),
                           input[input_position]};
      } else if (extension_source != phrase_type::npos) {
        phrases_.back() = {static_cast<Index>(extension_source),
                           static_cast<Index>(last_length + 1),
                           input[input_position]};
      } else {
        marked_boundaries.insert(lexicographic_position, latest);
        phrases_.push_back(
            {phrase_type::npos, Index{1}, input[input_position]});
      }
    }

    phrase_ends_.reserve(phrases_.size());
    std::size_t phrase_end = 0;
    for (const phrase_type& phrase : phrases_) {
      phrase_end += phrase.length;
      phrase_ends_.push_back(phrase_end);
    }
    if (phrase_end != original_size_) {
      throw std::logic_error("LZ-End phrase lengths disagree with input size");
    }
    if (protects_newlines_) {
      std::size_t newline_count = 0;
      for (const phrase_type& phrase : phrases_) {
        newline_count +=
            phrase.extension == static_cast<Symbol>('\n') ? 1U : 0U;
      }
      line_count_ = newline_count;
      if (!phrases_.empty() &&
          phrases_.back().extension != static_cast<Symbol>('\n')) {
        ++line_count_;
      }
    }
  }

  std::size_t original_size_ = 0;
  std::size_t line_count_ = 0;
  bool protects_newlines_ = false;
  std::vector<phrase_type> phrases_;
  std::vector<std::size_t> phrase_ends_;
};

}  // namespace pixie
