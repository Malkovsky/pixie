#pragma once

/**
 * @file lzend.h
 * @brief Common interface and phrase representation for LZ-End parsings.
 *
 * Include `<pixie/lzend/simple.h>` for native parsing or
 * `<pixie/lzend/index.h>` for persistent storage-backed indexes.
 */

#include <concepts>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace pixie {

/** @brief Unsigned code-unit type accepted by an LZ-End parser. */
template <class T>
concept LzEndSymbol = std::unsigned_integral<T> && !std::same_as<T, bool> &&
                      std::same_as<T, std::remove_cv_t<T>>;

/** @brief Unsigned phrase index and length type used by an LZ-End parser. */
template <class T>
concept LzEndIndex = std::unsigned_integral<T> && !std::same_as<T, bool> &&
                     std::same_as<T, std::remove_cv_t<T>> &&
                     (std::numeric_limits<T>::digits <=
                      std::numeric_limits<std::size_t>::digits);

/**
 * @brief One phrase in an LZ-End parsing.
 *
 * @details A phrase consists of `length - 1` copied symbols followed by
 * `extension`. For a copied phrase, `source` is the zero-based index of an
 * earlier phrase and the copied symbols are a suffix ending at that source
 * phrase's boundary. A one-symbol literal has `source == npos` and
 * `length == 1`.
 */
template <LzEndSymbol Symbol, LzEndIndex Index = std::size_t>
struct LzEndPhrase {
  /** @brief Sentinel source used by a one-symbol literal phrase. */
  static constexpr Index npos = std::numeric_limits<Index>::max();

  /** @brief Zero-based source phrase, or `npos` for a literal. */
  Index source = npos;

  /** @brief Phrase length including the final extension symbol. */
  Index length = 1;

  /** @brief Final symbol appended after the copied prefix. */
  Symbol extension{};

  friend bool operator==(const LzEndPhrase&, const LzEndPhrase&) = default;
};

/**
 * @brief Construction options shared by LZ-End implementations.
 */
struct LzEndOptions {
  /**
   * @brief Maximum phrase length, or `SIZE_MAX` for no explicit limit.
   * @details Limiting phrase length bounds the additive term in LZ-End random
   * access at the cost of potentially producing more phrases.
   */
  std::size_t max_phrase_length = std::numeric_limits<std::size_t>::max();

  /**
   * @brief Keep every LF byte as the extension of its phrase.
   * @details When enabled, a phrase boundary immediately after `Symbol{'\n'}`
   * is permanent and cannot be removed by a later phrase merge. This enables
   * line lookup through rank/select over the extension-symbol sequence.
   */
  bool protect_newlines = false;

  /**
   * @brief Additional permanent phrase boundaries as prefix lengths.
   * @details Values must be strictly increasing and lie in
   * `[1, input.size()]`. A value `k` requires a phrase to end immediately
   * before input position `k`. The span is read only during construction and
   * is not retained. Archive builders can use these boundaries to prevent a
   * phrase from crossing between logical entries.
   */
  std::span<const std::size_t> protected_boundaries{};
};

/**
 * @brief CRTP facade for an immutable LZ-End parsing.
 *
 * @details `Impl` must provide `size_impl()`, `original_size_impl()`,
 * `phrase_impl(position)`, `access_impl(position)`, `extract_impl(left,
 * right)`, `protects_newlines_impl()`, `line_count_impl()`, and
 * `extract_lines_impl(left, right)`. Phrase positions, sources, extracted text
 * positions, and line positions are zero-based. Implementations own their
 * parsing but need not retain the original input. Equal-length copy matches
 * may choose different valid earlier source phrases across implementations.
 *
 * @tparam Impl Concrete parsing implementation.
 * @tparam Symbol Unsigned input symbol type.
 * @tparam Index Unsigned phrase index and length type.
 */
template <class Impl, LzEndSymbol Symbol, LzEndIndex Index = std::size_t>
class LzEndBase {
 public:
  /** @brief Input and extension symbol type. */
  using symbol_type = Symbol;

  /** @brief Phrase source and length type. */
  using index_type = Index;

  /** @brief Public phrase representation. */
  using phrase_type = LzEndPhrase<Symbol, Index>;

  /** @brief Sentinel source used by literal phrases. */
  static constexpr Index npos = phrase_type::npos;

  /** @brief Return the number of phrases. */
  std::size_t size() const noexcept { return impl().size_impl(); }

  /** @brief Return whether the parsing contains no phrases. */
  bool empty() const noexcept { return size() == 0; }

  /** @brief Return the number of symbols represented by the parsing. */
  std::size_t original_size() const noexcept {
    return impl().original_size_impl();
  }

  /**
   * @brief Return one phrase by value.
   * @param position Zero-based phrase position in `[0, size())`.
   * @throws std::out_of_range if @p position is not a phrase position.
   */
  phrase_type operator[](std::size_t position) const {
    if (position >= size()) {
      throw std::out_of_range("LZ-End phrase position is out of range");
    }
    return impl().phrase_impl(position);
  }

  /**
   * @brief Return the symbol at a zero-based text position in [0,
   * original_size()).
   * @details Delegates a valid position to Impl::access_impl(position).
   * @throws std::out_of_range if position is outside the represented text.
   */
  Symbol access(std::size_t position) const {
    if (position >= original_size()) {
      throw std::out_of_range("LZ-End access position is out of range");
    }
    return impl().access_impl(position);
  }

  /**
   * @brief Extract the represented symbols in [@p left, @p right).
   * @param left First zero-based symbol position.
   * @param right One past the final symbol position.
   * @return Symbols in the requested half-open range. An empty range returns
   * an empty vector.
   * @throws std::out_of_range if `left > right` or `right > original_size()`.
   */
  std::vector<Symbol> extract(std::size_t left, std::size_t right) const {
    if (left > right || right > original_size()) {
      throw std::out_of_range("LZ-End extraction range is out of range");
    }
    return impl().extract_impl(left, right);
  }

  /**
   * @brief Return whether every LF symbol is protected as a phrase extension.
   */
  bool protects_newlines() const noexcept {
    return impl().protects_newlines_impl();
  }

  /**
   * @brief Return the number of LF-delimited lines in the represented text.
   * @details LF terminators belong to their lines. A trailing LF does not
   * create another line, while nonempty unterminated text has a final line.
   * @throws std::logic_error if newline protection was not enabled during
   * construction.
   */
  std::size_t line_count() const {
    if (!protects_newlines()) {
      throw std::logic_error("LZ-End line queries require protected newlines");
    }
    return impl().line_count_impl();
  }

  /**
   * @brief Extract zero-based half-open line range [@p left, @p right).
   * @details LF terminators are retained. Empty ranges are allowed.
   * @throws std::logic_error if newline protection was not enabled during
   * construction.
   * @throws std::out_of_range if `left > right` or `right > line_count()`.
   */
  std::vector<Symbol> extract_lines(std::size_t left, std::size_t right) const {
    if (!protects_newlines()) {
      throw std::logic_error("LZ-End line queries require protected newlines");
    }
    const std::size_t lines = impl().line_count_impl();
    if (left > right || right > lines) {
      throw std::out_of_range("LZ-End line range is out of range");
    }
    return impl().extract_lines_impl(left, right);
  }

  /**
   * @brief Reconstruct the complete original symbol sequence.
   * @details This validation-friendly decoder takes linear time and space and
   * independently checks every phrase. Use `extract()` when only a subrange
   * is needed.
   * @throws std::logic_error if the stored phrases violate the facade
   * contract.
   */
  std::vector<Symbol> decode() const {
    std::vector<Symbol> output;
    output.reserve(original_size());
    std::vector<std::size_t> phrase_ends;
    phrase_ends.reserve(size());

    for (std::size_t position = 0; position < size(); ++position) {
      const phrase_type phrase = impl().phrase_impl(position);
      const std::size_t length = static_cast<std::size_t>(phrase.length);
      if (length == 0) {
        throw std::logic_error("LZ-End phrase has zero length");
      }

      const std::size_t copied = length - 1;
      if (copied == 0) {
        if (phrase.source != npos) {
          throw std::logic_error("LZ-End literal has a source phrase");
        }
      } else {
        if (phrase.source == npos ||
            static_cast<std::size_t>(phrase.source) >= position) {
          throw std::logic_error("LZ-End copy source is not earlier");
        }
        const std::size_t source_end =
            phrase_ends[static_cast<std::size_t>(phrase.source)];
        if (copied > source_end) {
          throw std::logic_error("LZ-End copy exceeds its source prefix");
        }
        const std::size_t source_begin = source_end - copied;
        for (std::size_t offset = 0; offset < copied; ++offset) {
          output.push_back(output[source_begin + offset]);
        }
      }
      output.push_back(phrase.extension);
      phrase_ends.push_back(output.size());
    }

    if (output.size() != original_size()) {
      throw std::logic_error("LZ-End phrases disagree with original size");
    }
    return output;
  }

  /** @brief Return implementation-defined owned memory usage in bytes. */
  std::size_t memory_usage_bytes() const noexcept
    requires requires(const Impl& value) {
      { value.memory_usage_bytes_impl() } -> std::convertible_to<std::size_t>;
    }
  {
    return impl().memory_usage_bytes_impl();
  }

 private:
  /** @brief Return the concrete CRTP implementation. */
  const Impl& impl() const { return static_cast<const Impl&>(*this); }
};

}  // namespace pixie
