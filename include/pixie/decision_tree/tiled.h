#pragma once

#include <array>
#include <bit>
#include <type_traits>

#include "pixie/decision_tree/detail/kernels.h"
#include "pixie/decision_tree/detail/validate.h"

namespace pixie::decision_tree {

namespace detail {
struct TileAccess;
}

/// BFS-ordered tiles. Strides 96 and 128 hold three double or four float
/// levels. Float with 16-bit features requires 128. Stride 160 holds four
/// double levels with byte features (128 B thresholds, 16 B IDs, 16 B routing).
template <class T, std::size_t Stride = 96, class Feature = std::uint8_t>
class TiledTree : public DecisionTreeBase<TiledTree<T, Stride, Feature>, T> {
  static_assert(std::is_same_v<T, float> || std::is_same_v<T, double>);
  static_assert(std::is_same_v<Feature, std::uint8_t> ||
                std::is_same_v<Feature, std::uint16_t>);
  static_assert(Stride == 96 || Stride == 128 ||
                (Stride == 160 && std::is_same_v<T, double> &&
                 sizeof(Feature) == 1));
  static constexpr unsigned kSlots = Stride == 160 ? 16 : 64 / sizeof(T);
  using Mask = std::conditional_t<kSlots == 8, std::uint8_t, std::uint16_t>;

  struct alignas(Stride == 128 ? 64 : 32) Tile {
    // Unused lanes read feature zero, valid for any nonconstant tree.
    std::array<T, kSlots> thresholds{};
    std::array<Feature, kSlots> features{};
    std::uint32_t first_child;
    std::uint32_t first_leaf;
    Mask children = 0;
    Mask leaves = 0;
    Mask strict = 0;
    Mask nan_right = 0;
  };
  static_assert(sizeof(Tile) == Stride);

 public:
  /// Builds from n splits without retaining them. A nonempty original_ids
  /// receives n+1 source IDs in local leaf order. Throws invalid_argument for
  /// malformed trees, NaN thresholds, more than INT32_MAX splits, incorrect
  /// output size or feature indices that do not fit Feature.
  explicit TiledTree(std::span<const NumericSplit<T>> splits,
                     std::span<std::uint32_t> original_ids = {})
      : TiledTree(splits, original_ids, {}, 256) {}

 private:
  template <class, unsigned>
  friend class CategoricalForest;
  using Word = std::conditional_t<sizeof(T) == 4, std::uint32_t, std::uint64_t>;
  TiledTree(std::span<const NumericSplit<T>> splits,
            std::span<std::uint32_t> original_ids,
            std::span<const Word> predicates,
            unsigned first_category)
      : width_(detail::Validate<Feature>(splits, original_ids)),
        leaf_count_(splits.size() + 1) {
    if (splits.empty()) {
      if (!original_ids.empty()) {
        original_ids[0] = 0;
      }
      return;
    }
    std::vector<std::int32_t> roots{0};
    std::uint32_t leaf = 0;
    for (std::size_t i = 0; i < roots.size(); ++i) {
      auto& tile = tiles_.emplace_back();
      tile.first_child = roots.size();
      tile.first_leaf = leaf;
      // Padding reads feature zero. Mask it out of floating-point comparisons
      // when the entire row consists of integer words.
      Word categorical = first_category == 0 ? (1u << kSlots) - 1 : 0;
      // Recurse only inside this tile. Left-to-right exits give consecutive
      // IDs independently for the next BFS level and for leaf payloads.
      auto fill = [&](auto& self, std::int32_t node, unsigned lane,
                      unsigned begin, unsigned end) -> void {
        if (node < 0) {
          // All virtual slots in [begin,end) lead to the same early leaf.
          // Mark only its end so exclusive rank is constant over the interval.
          tile.leaves |= 1u << (end - 1);
          if (!original_ids.empty()) {
            original_ids[leaf] = ~node;
          }
          ++leaf;
        } else if (end - begin == 1) {
          tile.children |= 1u << begin;
          roots.push_back(node);
        } else {
          const auto& split = splits[node];
          tile.thresholds[lane] = split.threshold;
          if (!predicates.empty() && split.feature >= first_category) {
            tile.thresholds[lane] = std::bit_cast<T>(predicates[node]);
            categorical |= 1u << lane;
          }
          tile.features[lane] = static_cast<Feature>(split.feature);
          tile.strict |= unsigned(split.strict) << lane;
          tile.nan_right |= unsigned(split.nan_right) << lane;
          const unsigned middle = (begin + end) / 2;
          self(self, split.left, 2 * lane + 1, begin, middle);
          self(self, split.right, 2 * lane + 2, middle, end);
        }
      };
      fill(fill, roots[i], 0, 0, kSlots);
      // The padded comparison lane carries the categorical node mask.
      tile.thresholds.back() = std::bit_cast<T>(categorical);
    }
    tiles_.shrink_to_fit();
  }

 private:
  friend class DecisionTreeBase<TiledTree<T, Stride, Feature>, T>;
  friend struct detail::TileAccess;
  std::size_t width_;
  std::size_t leaf_count_;
  std::vector<Tile> tiles_;

  std::uint32_t evaluate_impl(std::span<const T> row) const {
    if (row.size() < width_) {
      throw std::invalid_argument("Short input row");
    }
    if (tiles_.empty()) {
      return 0;
    }
    const detail::Row<T> input(row);
    // The root starts at child 1 and leaf 0. Keep it off the dependent loop.
    const auto& root = tiles_.front();
    const unsigned first = detail::match(root, input);
    if (!(root.children & first)) {
      return static_cast<std::uint32_t>(
          std::popcount(root.leaves & (first - 1)));
    }
    std::uint32_t index = 1 + std::popcount(root.children & (first - 1));
    for (;;) {
      const auto& tile = tiles_[index];
      const unsigned exit = detail::match(tile, input);
      if (!(tile.children & exit)) {
        return tile.first_leaf + std::popcount(tile.leaves & (exit - 1));
      }
      index = tile.first_child + std::popcount(tile.children & (exit - 1));
    }
  }

  std::size_t leaf_count_impl() const noexcept { return leaf_count_; }
  std::size_t size_bytes_impl() const noexcept {
    return tiles_.capacity() * sizeof(Tile);
  }
};

}  // namespace pixie::decision_tree
