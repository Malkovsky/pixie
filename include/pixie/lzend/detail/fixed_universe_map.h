#pragma once

/**
 * @file fixed_universe_map.h
 * @brief Fixed-universe associative predecessor and successor queries.
 */

#include <bit>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

/// @cond PIXIE_LZEND_INTERNAL
namespace pixie::lzend_detail {

/**
 * @brief Map integer keys in `[0, universe)` with predecessor/successor lookup.
 *
 * @details A hierarchy of 64-bit summary vectors locates the previous or next
 * occupied key without pointer chasing. Updates and queries visit at most
 * `ceil(log_64(universe))` levels. Values are stored directly by key, which is
 * appropriate for the dense suffix-rank universe used during LZ-End parsing.
 */
template <class Value>
class FixedUniverseMap {
 public:
  struct Entry {
    std::size_t key;
    Value value;
  };

  explicit FixedUniverseMap(std::size_t universe) : values_(universe) {
    std::size_t word_count = (universe + kWordBits - 1) / kWordBits;
    while (word_count != 0) {
      levels_.emplace_back(word_count);
      if (word_count == 1) {
        break;
      }
      word_count = (word_count + kWordBits - 1) / kWordBits;
    }
  }

  void insert(std::size_t key, Value value) noexcept {
    values_[key] = value;
    std::size_t position = key;
    for (std::vector<std::uint64_t>& level : levels_) {
      const std::size_t word = position / kWordBits;
      const std::uint64_t mask = std::uint64_t{1} << (position % kWordBits);
      const bool word_was_empty = level[word] == 0;
      level[word] |= mask;
      if (!word_was_empty) {
        break;
      }
      position = word;
    }
  }

  void erase(std::size_t key) noexcept {
    std::size_t position = key;
    for (std::vector<std::uint64_t>& level : levels_) {
      const std::size_t word = position / kWordBits;
      const std::uint64_t mask = std::uint64_t{1} << (position % kWordBits);
      level[word] &= ~mask;
      if (level[word] != 0) {
        break;
      }
      position = word;
    }
  }

  /** @brief Return the entry with the greatest key strictly below @p key. */
  std::optional<Entry> predecessor(std::size_t key) const noexcept {
    const std::optional<std::size_t> found = previous_at_level(0, key);
    if (!found.has_value()) {
      return std::nullopt;
    }
    return Entry{*found, values_[*found]};
  }

  /** @brief Return the entry with the least key strictly above @p key. */
  std::optional<Entry> successor(std::size_t key) const noexcept {
    if (key + 1 == 0) {
      return std::nullopt;
    }
    const std::optional<std::size_t> found = next_at_level(0, key + 1);
    if (!found.has_value()) {
      return std::nullopt;
    }
    return Entry{*found, values_[*found]};
  }

 private:
  static constexpr std::size_t kWordBits = 64;

  std::optional<std::size_t> previous_at_level(
      std::size_t level_index,
      std::size_t position) const noexcept {
    if (position == 0 || level_index >= levels_.size()) {
      return std::nullopt;
    }
    const std::vector<std::uint64_t>& level = levels_[level_index];
    const std::size_t word = (position - 1) / kWordBits;
    const std::size_t offset = position % kWordBits;
    const std::uint64_t mask =
        offset == 0 ? ~std::uint64_t{0} : (std::uint64_t{1} << offset) - 1;
    const std::uint64_t candidates = level[word] & mask;
    if (candidates != 0) {
      return word * kWordBits + (kWordBits - 1 - std::countl_zero(candidates));
    }

    const std::optional<std::size_t> previous_word =
        previous_at_level(level_index + 1, word);
    if (!previous_word.has_value()) {
      return std::nullopt;
    }
    const std::uint64_t contents = level[*previous_word];
    return *previous_word * kWordBits +
           (kWordBits - 1 - std::countl_zero(contents));
  }

  std::optional<std::size_t> next_at_level(
      std::size_t level_index,
      std::size_t position) const noexcept {
    if (level_index >= levels_.size()) {
      return std::nullopt;
    }
    const std::vector<std::uint64_t>& level = levels_[level_index];
    const std::size_t word = position / kWordBits;
    if (word >= level.size()) {
      return std::nullopt;
    }
    const std::size_t offset = position % kWordBits;
    const std::uint64_t candidates =
        level[word] & (~std::uint64_t{0} << offset);
    if (candidates != 0) {
      return word * kWordBits + std::countr_zero(candidates);
    }

    const std::optional<std::size_t> next_word =
        next_at_level(level_index + 1, word + 1);
    if (!next_word.has_value()) {
      return std::nullopt;
    }
    const std::uint64_t contents = level[*next_word];
    return *next_word * kWordBits + std::countr_zero(contents);
  }

  std::vector<std::vector<std::uint64_t>> levels_;
  std::vector<Value> values_;
};

}  // namespace pixie::lzend_detail
/// @endcond
