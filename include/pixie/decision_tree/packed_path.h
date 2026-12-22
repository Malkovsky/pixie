#pragma once

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <set>
#include <span>
#include <stdexcept>
#include <tuple>
#include <vector>

#include "pixie/decision_tree/detail/irregular.h"
#include "pixie/decision_tree/path_mask.h"

namespace pixie::decision_tree {

/// Experimental single-row exclusion masks over connected 31-split tiles.
/// Root tiles share SIMD bin rows. Only selected child tiles are evaluated.
class PackedPathForest {
  using Mask = PathMaskForest::Mask;
  using Table = PathMaskForest::Table;
  using Groups = PathMaskForest::Groups;
  using Tree = std::vector<MixedSplit<double>>;
  static constexpr std::size_t lanes = 128;
  static constexpr std::size_t category_budget = 32768;

  struct Block {
    std::size_t count;
    std::vector<Table> tables;
  };
  struct Tile {
    std::size_t offset;
    std::vector<Table> tables;
  };
  struct Exit {
    double value;
    std::size_t child;  // One-based tile index, zero for a terminal.
  };

  std::size_t width_ = 0;
  std::vector<Block> blocks_;
  std::vector<std::size_t> roots_;
  std::vector<Tile> children_;
  std::vector<Exit> exits_;

  // Each distinct predicate contributes at most two bins (including a
  // possible NaN or other bin). Cap dense forest-wide masks at 4 MiB.
  static bool single_block(std::span<const Tree> trees) {
    if (trees.empty() || std::ranges::any_of(trees, [](const Tree& tree) {
          return tree.size() > 31;
        })) {
      return false;
    }
    const auto limit = (1u << 19) / trees.size();
    enum Kind { Strict, Inclusive, Category };
    std::set<std::tuple<std::uint32_t, Kind, double>> predicates;
    for (const auto& tree : trees) {
      for (const auto& [s, categories] : tree) {
        if (categories.empty()) {
          if (std::isnan(s.threshold)) {
            throw std::invalid_argument("NaN threshold");
          }
          predicates.emplace(s.feature, s.strict ? Strict : Inclusive,
                             s.threshold);
          if (predicates.size() > limit) {
            return false;
          }
        }
        for (auto id : categories) {
          predicates.emplace(s.feature, Category, id);
          if (predicates.size() > limit) {
            return false;
          }
        }
      }
    }
    return true;
  }

  void append(const Tree& tree,
              std::span<const double> values,
              Groups& roots,
              std::size_t lane) {
    roots_.push_back(exits_.size());
    if (tree.empty()) {
      exits_.push_back({values.front(), 0});
      return;
    }
    std::vector<NumericSplit<double>> splits;
    splits.reserve(tree.size());
    for (const auto& [split, categories] : tree) {
      if (split.feature == UINT32_MAX) {
        throw std::invalid_argument("Invalid feature");
      }
      auto& s = splits.emplace_back(split);
      if (!categories.empty()) {
        s.threshold = 0;
      }
    }
    width_ =
        std::max(width_, detail::Validate<std::uint32_t, double>(splits, {}));
    const auto [choices, count] =
        detail::partition_tiles<31, double>(splits, {});
    const auto base = children_.size();
    std::vector<std::int32_t> pending{0};
    pending.reserve(count);
    for (std::size_t t = 0; t < pending.size(); ++t) {
      const auto offset = exits_.size();
      Groups local;
      auto& groups = t ? local : roots;
      // Recurse only inside the tile. A cut edge contributes one DFS exit
      // just like a leaf, with its child tile scheduled in queue order.
      auto visit = [&](auto& self, std::int32_t i, unsigned n) -> Mask {
        if (!n) {
          const auto bit = Mask{1} << (exits_.size() - offset);
          if (i < 0) {
            exits_.push_back({values[~i], 0});
          } else {
            exits_.push_back({0, base + pending.size()});
            pending.push_back(i);
          }
          return bit;
        }
        const auto& node = tree[i];
        const auto l = choices[i][n];
        const auto left = self(self, node.split.left, l);
        groups[{node.split.feature, !node.categories.empty()}].push_back(
            {t ? 0 : lane, left, &node});
        return left | self(self, node.split.right, n - 1 - l);
      };
      const auto root = pending[t];
      visit(visit, root, choices[root][0]);
      if (t) {
        children_.push_back({offset, PathMaskForest::build_tables(local, 1)});
      }
    }
  }

 public:
  /// Copies mixed trees and n+1 values per tree indexed by original leaf ID.
  /// Throws invalid_argument for malformed trees, mismatched counts,
  /// UINT32_MAX features or NaN numeric thresholds, length_error for oversized
  /// tables.
  PackedPathForest(std::span<const Tree> trees,
                   std::span<const std::vector<double>> leaf_values) {
    if (trees.size() != leaf_values.size()) {
      throw std::invalid_argument("Mismatched tree and value counts");
    }
    for (std::size_t t = 0; t < trees.size(); ++t) {
      if (leaf_values[t].size() != trees[t].size() + 1) {
        throw std::invalid_argument("Invalid leaf value count");
      }
    }
    // Limit replication across unrelated roots. A tree with a large category
    // domain gets a block to itself. Child tables always have stride one.
    const bool dense = single_block(trees);
    for (std::size_t base = 0; base < trees.size();) {
      std::size_t count = 0, budget = category_budget;
      if (dense) {
        count = trees.size();
      }
      while (count < lanes && base + count < trees.size()) {
        const auto& tree = trees[base + count];
        std::size_t ids = 0;
        for (const auto& node : tree) {
          ids += std::min(category_budget + 1 - ids, node.categories.size());
        }
        if (count && ids > budget) {
          break;
        }
        ++count;
        if (ids >= budget) {
          break;
        }
        budget -= ids;
      }
      Groups roots;
      for (std::size_t i = 0; i < count; ++i) {
        append(trees[base + i], leaf_values[base + i], roots, i);
      }
      blocks_.push_back({count, PathMaskForest::build_tables(roots, count)});
      base += count;
    }
  }

  /// Raw sum in source tree order, zero for an empty forest. Borrows row
  /// for this call and throws invalid_argument if a feature is missing.
  double evaluate(std::span<const double> row) const {
    if (row.size() < width_) {
      throw std::invalid_argument("Short input row");
    }
    double sum = 0;
    std::size_t tree = 0;
    for (const auto& block : blocks_) {
      for (std::size_t base = 0; base < block.count; base += 1024) {
        const auto n = std::min<std::size_t>(1024, block.count - base);
        alignas(64) Mask failed[1024];
        PathMaskForest::combine(block.tables, row, block.count, base, n,
                                failed);
        for (std::size_t i = 0; i < n; ++i) {
          auto exit = exits_[roots_[tree++] + std::countr_one(failed[i])];
          while (exit.child) {
            const auto& tile = children_[exit.child - 1];
            Mask mask = 0;
            for (const auto& table : tile.tables) {
              if (const auto bin = table.bin(row[table.feature])) {
                mask |= table.masks[bin - 1];
              }
            }
            exit = exits_[tile.offset + std::countr_one(mask)];
          }
          sum += exit.value;
        }
      }
    }
    return sum;
  }

  /// Owned buffer capacity excluding this object, allocator overhead and
  /// construction scratch.
  std::size_t size_bytes() const noexcept {
    auto bytes = blocks_.capacity() * sizeof(Block) +
                 roots_.capacity() * sizeof(std::size_t) +
                 children_.capacity() * sizeof(Tile) +
                 exits_.capacity() * sizeof(Exit);
    for (const auto& block : blocks_) {
      bytes += PathMaskForest::table_bytes(block.tables);
    }
    for (const auto& tile : children_) {
      bytes += PathMaskForest::table_bytes(tile.tables);
    }
    return bytes;
  }
};

}  // namespace pixie::decision_tree
