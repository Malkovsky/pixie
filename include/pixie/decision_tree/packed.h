#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "pixie/decision_tree.h"
#include "pixie/decision_tree/detail/kernels.h"
#include "pixie/decision_tree/detail/validate.h"

namespace pixie::decision_tree {
namespace detail {
struct TileAccess;
}

/// Four-level BFS tiles with 16-bit feature IDs. Each tile occupies 96 bytes
/// for float or 160 bytes for double.
template <class T>
class PackedTree : public DecisionTreeBase<PackedTree<T>, T> {
  static_assert(std::is_same_v<T, float> || std::is_same_v<T, double>);
  static_assert(std::numeric_limits<T>::is_iec559);
  static constexpr bool kFloat = std::is_same_v<T, float>;
  using Offset = std::conditional_t<kFloat, std::uint8_t, std::uint16_t>;
  using Bits = std::conditional_t<kFloat, std::uint32_t, std::uint64_t>;
  using Mask = std::uint16_t;
  struct Empty {};
  static constexpr Mask kHasLeaves = 0x8000;
  static constexpr std::uint32_t kLeafTag = 0x7fc10000u;

  // IEEE nextafter(x, -infinity) without raising underflow or overflow.
  // Stepping beyond -infinity gives a reserved NaN instead.
  static T predecessor(T x) noexcept {
    constexpr Bits sign = Bits{1} << (sizeof(T) * 8 - 1);
    const Bits bits = std::bit_cast<Bits>(x);
    if ((bits & ~sign) == 0) {
      return std::bit_cast<T>(sign | 1);
    }
    if (bits == std::bit_cast<Bits>(-std::numeric_limits<T>::infinity())) {
      return -std::numeric_limits<T>::quiet_NaN();
    }
    return std::bit_cast<T>((bits & sign) ? bits + 1 : bits - 1);
  }

  struct alignas(32) Tile {
    std::array<T, 15> thresholds{};
    std::array<std::uint16_t, 15> features{};
    Offset first_child;
    Offset first_leaf;
    Mask children = 0;
    Mask nan_right = 0;
    [[no_unique_address]] std::conditional_t<kFloat, Empty, Mask> leaves{};

    void set_leaves(Mask mask) noexcept {
      if constexpr (kFloat) {
        // An early leaf spans at least one pair of exits. Its first exit
        // has no rank marker, and the split above that pair is unused.
        const Mask missing = ~(children | mask);
        if (missing) {
          const unsigned lane = 7 + std::countr_zero(missing) / 2;
          thresholds[lane] = std::bit_cast<float>(kLeafTag | mask);
          nan_right |= kHasLeaves;
        }
      } else {
        leaves = mask;
      }
    }

    Mask leaf_mask() const noexcept {
      if constexpr (kFloat) {
        if (nan_right & kHasLeaves) {
          for (unsigned i = 7; i < 15; ++i) {
            const auto bits = std::bit_cast<std::uint32_t>(thresholds[i]);
            if ((bits & 0xffff0000u) == kLeafTag) {
              return static_cast<Mask>(bits);
            }
          }
        }
        return static_cast<Mask>(~children);
      } else {
        return leaves;
      }
    }

    unsigned match(const detail::Row<T>& input) const noexcept {
      // The kernel loads 16 lanes. Padding and unused IDs read feature 0.
      struct Padded {
        std::array<T, 16> thresholds;
        std::array<std::uint16_t, 16> features;
        Mask strict;
        Mask nan_right;
      } staged{};
      std::copy(thresholds.begin(), thresholds.end(),
                staged.thresholds.begin());
      std::copy(features.begin(), features.end(), staged.features.begin());
      staged.nan_right = nan_right & ~kHasLeaves;
      return detail::match(staged, input);
    }
  };
  static_assert(sizeof(Tile) == (kFloat ? 96 : 160));

 public:
  /// Owns a packed copy of the tree. A nonempty original_ids receives source
  /// IDs in local leaf order. Throws invalid_argument for malformed trees,
  /// NaN thresholds, wrong map size, features above 65535, or more than 256
  /// (float) or 65536 (double) leaves.
  explicit PackedTree(std::span<const NumericSplit<T>> splits,
                      std::span<std::uint32_t> original_ids = {}) {
    if (splits.size() > std::numeric_limits<Offset>::max()) {
      throw std::invalid_argument("Too many leaves for packed tree");
    }
    width_ = detail::Validate<std::uint16_t>(splits, original_ids);
    leaf_count_ = splits.size() + 1;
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
      tile.first_child = static_cast<Offset>(roots.size());
      tile.first_leaf = static_cast<Offset>(leaf);
      Mask leaves = 0;
      auto fill = [&](auto& self, std::int32_t node, unsigned lane,
                      unsigned begin, unsigned end) -> void {
        if (node < 0) {
          // Exclusive rank is constant throughout an early leaf's interval.
          leaves |= 1u << (end - 1);
          if (!original_ids.empty()) {
            original_ids[leaf] = ~node;
          }
          ++leaf;
        } else if (end - begin == 1) {
          tile.children |= 1u << begin;
          roots.push_back(node);
        } else {
          const auto& split = splits[node];
          const T t =
              split.strict ? predecessor(split.threshold) : split.threshold;
          // x > NaN is false for every numeric x. Swap both branches and
          // the missing-value direction for the strict -infinity sentinel.
          const bool swap = std::isnan(t);
          tile.thresholds[lane] = t;
          tile.features[lane] = static_cast<std::uint16_t>(split.feature);
          tile.nan_right |= unsigned(split.nan_right != swap) << lane;
          const unsigned middle = (begin + end) / 2;
          self(self, swap ? split.right : split.left, 2 * lane + 1, begin,
               middle);
          self(self, swap ? split.left : split.right, 2 * lane + 2, middle,
               end);
        }
      };
      fill(fill, roots[i], 0, 0, 16);
      tile.set_leaves(leaves);
    }
    tiles_.shrink_to_fit();
  }

 private:
  friend class DecisionTreeBase<PackedTree<T>, T>;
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
    std::uint32_t index = 0;
    for (;;) {
      const auto& tile = tiles_[index];
      const unsigned exit = tile.match(input);
      if (!(tile.children & exit)) {
        return tile.first_leaf + std::popcount(tile.leaf_mask() & (exit - 1));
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
