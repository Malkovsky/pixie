#pragma once

#include <array>
#include <bit>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "pixie/decision_tree/detail/irregular.h"
#include "pixie/decision_tree/detail/kernels.h"
#include "pixie/decision_tree/detail/validate.h"

namespace pixie::decision_tree {

/// Connected tiles of at most K splits (7 or 15). The partition minimizes
/// the sum of tile-root weights, breaking ties by fewer tiles. Expanded uses
/// two path masks per exit instead of a four-bit interval start per split.
/// Shared (K=7, !Expanded) indexes a common path table by ordered shape.
template <class T, unsigned K, bool Expanded = false, bool Shared = false>
class IrregularTree
    : public DecisionTreeBase<IrregularTree<T, K, Expanded, Shared>, T> {
  static_assert(K == 7 || K == 15);
  static_assert(!Shared || (K == 7 && !Expanded));
  static_assert(std::is_same_v<T, float> || std::is_same_v<T, double>);
  using Mask = std::conditional_t<K == 7, std::uint8_t, std::uint16_t>;
  using Word = std::conditional_t<sizeof(T) == 4, std::uint32_t, std::uint64_t>;

  struct alignas(16) InlineTile {
    std::array<T, K + 1> thresholds{};
    std::array<std::uint8_t, K + 1> features{};
    std::uint32_t first_child;
    std::uint32_t first_leaf;
    Mask children = 0;
    Mask strict = 0;
    Mask nan_right = 0;
    std::conditional_t<Expanded, detail::ExitPaths<K>, detail::ExitIntervals<K>>
        exits;
  };

  // The low byte of the padded lane holds the category mask. Store the
  // child mask in the next byte and, for double, the leaf base above it.
  // Exponent bits remain clear, so the padding cannot be a signaling NaN.
  struct alignas(16) SharedTile {
    std::array<T, 8> thresholds{};
    std::array<std::uint8_t, 8> features{};
    std::uint32_t first_child;
    Mask strict = 0;
    Mask nan_right = 0;
    detail::SharedPaths exits;
    struct Empty {};
    [[no_unique_address]] std::
        conditional_t<sizeof(T) == 4, std::uint32_t, Empty> leaf;
  };
  using Tile = std::conditional_t<Shared, SharedTile, InlineTile>;
  static_assert(!Shared || sizeof(Tile) == (sizeof(T) == 4 ? 64 : 80));

 public:
  /// Owns a copy of the representation. For n splits, nonempty original_ids
  /// receives n+1 source leaf IDs in local order. Optional weights and
  /// categorical flags index the original n splits. Missing weights count
  /// leaves below each split. Flag 0 (default) is numeric. Flag 1 interprets
  /// the threshold and prepared row value as bit-cast unsigned words and
  /// goes left iff their intersection is nonzero, ignoring strict/nan_right.
  /// Throws invalid_argument for wrong sizes, flags above 1, invalid trees,
  /// more than INT32_MAX splits, features above 255 or NaN numeric thresholds.
  explicit IrregularTree(std::span<const NumericSplit<T>> splits,
                         std::span<std::uint32_t> original_ids = {},
                         std::span<const std::uint32_t> weights = {},
                         std::span<const std::uint8_t> categorical = {})
      : leaf_count_(splits.size() + 1) {
    if ((!weights.empty() && weights.size() != splits.size()) ||
        (!categorical.empty() && categorical.size() != splits.size()) ||
        splits.size() > std::numeric_limits<std::int32_t>::max()) {
      throw std::invalid_argument("Invalid split or annotation count");
    }
    if (categorical.empty()) {
      width_ = detail::Validate<std::uint8_t>(splits, original_ids);
    } else {
      // Keep arbitrary predicate words out of numeric NaN validation.
      std::vector<NumericSplit<T>> numeric(splits.begin(), splits.end());
      for (std::size_t i = 0; i < splits.size(); ++i) {
        if (categorical[i] > 1) {
          throw std::invalid_argument("Invalid categorical flag");
        }
        if (categorical[i]) {
          numeric[i].threshold = 0;
          mixed_ = true;
        }
      }
      width_ = detail::Validate<std::uint8_t, T>(numeric, original_ids);
    }
    if (splits.empty()) {
      if (!original_ids.empty()) {
        original_ids[0] = 0;
      }
      return;
    }

    const auto [choices, count] = detail::partition_tiles<K>(splits, weights);
    tiles_.reserve(count);
    std::vector<std::int32_t> roots{0};
    roots.reserve(count);
    std::uint32_t leaf = 0;
    for (std::size_t i = 0; i < roots.size(); ++i) {
      auto& tile = tiles_.emplace_back();
      tile.first_child = roots.size();
      const auto first_leaf = leaf;
      Mask children = 0;
      if constexpr (Expanded) {
        tile.exits.required.fill(1);
      }
      // Mask out padding too: feature zero can hold an arbitrary bitmap.
      Word categories = mixed_ ? (2u << K) - 1 : 0;
      auto fill = [&](auto& self, std::int32_t node, unsigned size,
                      unsigned begin, unsigned path,
                      unsigned right) -> unsigned {
        if (!size) {
          if constexpr (Expanded) {
            tile.exits.relevant[begin] = path;
            tile.exits.required[begin] = right;
          }
          if (node >= 0) {
            children |= 1u << begin;
            roots.push_back(node);
          } else {
            if (!original_ids.empty()) {
              original_ids[leaf] = ~node;
            }
            ++leaf;
          }
          return 0;
        }
        const auto& split = splits[node];
        const unsigned left = choices[node][size];
        const unsigned lane = begin + left;
        const unsigned bit = 1u << lane;
        if constexpr (!Expanded && !Shared) {
          tile.exits.set(lane, begin);
        }
        tile.features[lane] = static_cast<std::uint8_t>(split.feature);
        tile.thresholds[lane] = split.threshold;
        tile.strict |= unsigned(split.strict) << lane;
        tile.nan_right |= unsigned(split.nan_right) << lane;
        if (mixed_ && !categorical[node]) {
          categories &= ~bit;
        }
        const unsigned a =
            self(self, split.left, left, begin, path | bit, right);
        const unsigned b = self(self, split.right, size - left - 1, lane + 1,
                                path | bit, right | bit);
        if constexpr (Shared) {
          return detail::SharedPaths::rank(size, left, a, b);
        }
        return 0;
      };
      const unsigned size = choices[roots[i]][0];
      const unsigned rank = fill(fill, roots[i], size, 0, 0, 0);
      if constexpr (Shared) {
        tile.exits.id = detail::SharedPaths::offsets[size] + rank;
        categories |= Word(children) << 8;
        if constexpr (sizeof(T) == 8) {
          categories |= Word(first_leaf) << 16;
        } else {
          tile.leaf = first_leaf;
        }
      } else {
        tile.children = children;
        tile.first_leaf = first_leaf;
      }
      tile.thresholds.back() = std::bit_cast<T>(categories);
    }
  }

  /// Fixed path-table bytes shared by all Shared trees of either precision.
  /// Not included in size_bytes(). Zero for inline decoders.
  [[nodiscard]] static constexpr std::size_t shared_bytes() noexcept {
    return Shared ? sizeof(detail::SharedPaths::table) : 0;
  }

  /// Number of stored tiles, zero for a constant tree.
  [[nodiscard]] std::size_t tile_count() const noexcept {
    return tiles_.size();
  }

  /// Counts tiles traversed by evaluate(row), zero for a constant tree.
  /// Borrows row for this call and throws invalid_argument for a short row.
  [[nodiscard]] std::size_t visits(std::span<const T> row) const {
    return walk<true>(row);
  }

 private:
  friend class DecisionTreeBase<IrregularTree<T, K, Expanded, Shared>, T>;
  std::size_t width_;
  std::size_t leaf_count_;
  std::vector<Tile> tiles_;
  bool mixed_ = false;

  template <bool Count, int Bits>
  std::uint32_t traverse(const detail::Row<T>& input) const noexcept {
    std::uint32_t index = 0, visits = 0;
    for (;;) {
      const auto& tile = tiles_[index];
      ++visits;
      const unsigned exit =
          tile.exits.match(detail::decisions<Bits>(tile, input));
      // BFS numbers child tiles and leaves independently in exit order.
      Mask children;
      if constexpr (Shared) {
        children =
            static_cast<Mask>(std::bit_cast<Word>(tile.thresholds.back()) >> 8);
      } else {
        children = tile.children;
      }
      const unsigned prior = std::popcount(children & (exit - 1));
      if (!(children & exit)) {
        if constexpr (Count) {
          return visits;
        }
        const unsigned offset = std::countr_zero(exit) - prior;
        if constexpr (!Shared) {
          return tile.first_leaf + offset;
        } else if constexpr (sizeof(T) == 8) {
          return (std::bit_cast<Word>(tile.thresholds.back()) >> 16) + offset;
        } else {
          return tile.leaf + offset;
        }
      }
      index = tile.first_child + prior;
    }
  }

  template <bool Count>
  std::uint32_t walk(std::span<const T> row) const {
    if (row.size() < width_) {
      throw std::invalid_argument("Short input row");
    }
    if (tiles_.empty()) {
      return 0;
    }
    const detail::Row<T> input(row);
    return mixed_ ? traverse<Count, 0>(input) : traverse<Count, -1>(input);
  }

  std::uint32_t evaluate_impl(std::span<const T> row) const {
    return walk<false>(row);
  }
  std::size_t leaf_count_impl() const noexcept { return leaf_count_; }
  std::size_t size_bytes_impl() const noexcept {
    return tiles_.capacity() * sizeof(Tile);
  }
};

}  // namespace pixie::decision_tree
