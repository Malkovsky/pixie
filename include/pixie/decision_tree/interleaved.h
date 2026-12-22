#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <vector>

#include "pixie/decision_tree.h"
#include "pixie/decision_tree/batch.h"
#include "pixie/decision_tree/detail/kernels.h"

namespace pixie::decision_tree {
template <class T, unsigned Bits>
class CategoricalForest;
namespace detail {
struct TileAccess {
  template <class Tree>
  static const auto& get(const Tree& tree, std::uint32_t index) {
    return tree.tiles_[index];
  }

  template <class Tile, class T>
  static unsigned exit(const Tile& tile, const Row<T>& input) {
    if constexpr (requires { tile.match(input); }) {
      return tile.match(input);
    } else {
      return match(tile, input);
    }
  }

  template <class Tile>
  static unsigned leaves(const Tile& tile) {
    if constexpr (requires { tile.leaf_mask(); }) {
      return tile.leaf_mask();
    } else {
      return tile.leaves;
    }
  }
};
}  // namespace detail

/// Owns tiled trees and their local-to-original leaf permutations. Traversals
/// share one prepared row and keep independent tile indices in flight.
template <class Tree>
class InterleavedForest {
  using T = typename Tree::value_type;
  struct Entry {
    Tree tree;
    std::size_t base;
  };
  std::vector<Entry> trees_;
  std::vector<std::uint32_t> ids_;
  std::size_t width_ = 0;

 public:
  /// Copies the forest in input order. Each tree must satisfy Tree's
  /// constructor requirements, including its feature and offset limits.
  explicit InterleavedForest(
      std::span<const std::vector<NumericSplit<T>>> trees) {
    trees_.reserve(trees.size());
    std::size_t total = 0;
    for (const auto& splits : trees) {
      total += splits.size() + 1;
    }
    ids_.resize(total);
    std::size_t base = 0;
    for (const auto& splits : trees) {
      auto mapping = std::span(ids_).subspan(base, splits.size() + 1);
      trees_.push_back({Tree(splits, mapping), base});
      base += mapping.size();
      for (const auto& split : splits) {
        width_ = std::max(width_, std::size_t(split.feature) + 1);
      }
    }
  }

  /// Owned buffer capacities in bytes, including the original-ID mappings.
  std::size_t size_bytes() const noexcept {
    auto bytes = trees_.capacity() * sizeof(Entry) +
                 ids_.capacity() * sizeof(std::uint32_t);
    for (const auto& entry : trees_) {
      bytes += entry.tree.size_bytes();
    }
    return bytes;
  }

  /// Evaluates a row-major batch in blocks of tree_block trees (1 for
  /// tree-major). Input and output must be disjoint, with count rows of width
  /// features and count rows of tree-count original IDs. Invalid sizes or zero
  /// block throw invalid_argument. Neither span is retained.
  void blocked(std::span<const T> rows,
               std::size_t count,
               std::size_t width,
               std::span<std::uint32_t> out,
               unsigned tree_block = 4) const {
    check_batch(rows, count, width, out);
    if (!tree_block) {
      throw std::invalid_argument("Empty tree block");
    }
    for (std::size_t t = 0; t < trees_.size(); t += tree_block) {
      const auto end = t + std::min<std::size_t>(tree_block, trees_.size() - t);
      for (std::size_t i = 0; i < count; ++i) {
        const auto row = rows.subspan(i * width, width);
        for (auto j = t; j < end; ++j) {
          const auto& e = trees_[j];
          out[i * trees_.size() + j] = ids_[e.base + e.tree.evaluate(row)];
        }
      }
    }
  }

  /// Same spans and original-ID order as blocked. Transposes up to 64 samples
  /// at a time into caller-owned, disjoint scratch (64 values per input
  /// column). Throws invalid_argument if scratch is short. At or below cutoff
  /// active samples, finish each path with vertical SIMD starting at its
  /// current tile.
  void sliced(std::span<const T> rows,
              std::size_t count,
              std::size_t width,
              std::span<std::uint32_t> out,
              std::span<T> scratch,
              unsigned cutoff = 0) const {
    check_batch(rows, count, width, out);
    if (scratch.size() / 64 < width_) {
      throw std::invalid_argument("Short column scratch");
    }
    using Access = detail::TileAccess;
    using Mask = std::uint64_t;
    struct Work {
      Mask active;
      std::uint32_t index;
    };
    if (trees_.empty()) {
      return;
    }
    for (std::size_t base = 0; base < count; base += 64) {
      const unsigned n = std::min<std::size_t>(64, count - base);
      for (std::size_t j = 0; j < width_; ++j) {
        auto* column = scratch.data() + j * 64;
        for (unsigned i = 0; i < n; ++i) {
          column[i] = rows[(base + i) * width + j];
        }
        std::fill(column + n, column + 64, T{});
      }
      for (std::size_t t = 0; t < trees_.size(); ++t) {
        const auto& entry = trees_[t];
        auto emit = [&](Mask samples, unsigned leaf) {
          const auto id = ids_[entry.base + leaf];
          for (; samples; samples &= samples - 1) {
            out[(base + std::countr_zero(samples)) * trees_.size() + t] = id;
          }
        };
        const Mask all = ~Mask{0} >> (64 - n);
        if (entry.tree.leaf_count() == 1) {
          emit(all, 0);
          continue;
        }
        // Pending groups are disjoint and nonempty, even on a deep spine.
        Work pending[64];
        pending[0] = {all, 0};
        unsigned size = 1;
        while (size) {
          const auto [active, index] = pending[--size];
          if (unsigned(std::popcount(active)) <= cutoff) {
            for (auto bits = active; bits; bits &= bits - 1) {
              const auto i = base + std::countr_zero(bits);
              const detail::Row<T> input(rows.subspan(i * width, width));
              auto node = index;
              for (;;) {
                const auto& tile = Access::get(entry.tree, node);
                const auto exit = Access::exit(tile, input);
                if (!(tile.children & exit)) {
                  emit(bits & -bits,
                       tile.first_leaf +
                           std::popcount(Access::leaves(tile) & (exit - 1)));
                  break;
                }
                node = tile.first_child +
                       std::popcount(tile.children & (exit - 1));
              }
            }
            continue;
          }
          const auto& tile = Access::get(entry.tree, index);
          constexpr unsigned slots =
              std::tuple_size_v<decltype(tile.thresholds)> == 8 ? 8 : 16;
          unsigned strict = 0;
          if constexpr (requires { tile.strict; }) {
            strict = tile.strict;
          }
          // Propagate sample sets down the implicit heap. Early leaf exits
          // have the same exclusive rank, regardless of padding decisions.
          Mask paths[2 * slots];
          paths[1] = active;
          for (unsigned j = 1; j < slots; ++j) {
            const auto lane = j - 1;
            const auto right =
                detail::right_mask(scratch.data() + 64u * tile.features[lane],
                                   tile.thresholds[lane], (strict >> lane) & 1u,
                                   (tile.nan_right >> lane) & 1u, n);
            paths[2 * j] = paths[j] & ~right;
            paths[2 * j + 1] = paths[j] & right;
          }
          const auto leaves = Access::leaves(tile);
          for (unsigned j = 0; j < slots; ++j) {
            const auto samples = paths[slots + j];
            if (!samples) {
              continue;
            }
            const unsigned exit = 1u << j;
            if (tile.children & exit) {
              const unsigned child =
                  tile.first_child + std::popcount(tile.children & (exit - 1));
              pending[size++] = {samples, child};
            } else {
              emit(samples,
                   tile.first_leaf + std::popcount(leaves & (exit - 1)));
            }
          }
        }
      }
    }
  }

  /// Writes one original leaf ID per tree. Borrows nonoverlapping spans only
  /// during the call. Throws invalid_argument for a short row or wrong output
  /// length. Group=1 uses ordinary per-tree evaluation as a control.
  template <unsigned Group = 4>
  void evaluate(std::span<const T> row, std::span<std::uint32_t> out) const {
    static_assert(Group >= 1 && Group <= 32);
    if (row.size() < width_ || out.size() != trees_.size()) {
      throw std::invalid_argument("Invalid forest span size");
    }
    if constexpr (Group == 1) {
      for (std::size_t i = 0; i < trees_.size(); ++i) {
        const auto& entry = trees_[i];
        out[i] = ids_[entry.base + entry.tree.evaluate(row)];
      }
      return;
    }
    traverse<Group>(row, out, [](const auto& tile, const auto& input) {
      return detail::TileAccess::exit(tile, input);
    });
  }

 private:
  template <class, unsigned>
  friend class CategoricalForest;
  template <unsigned Group, class Match>
  void traverse(std::span<const T> row,
                std::span<std::uint32_t> out,
                Match match) const {
    using Access = detail::TileAccess;
    const detail::Row<T> input(row);
    for (std::size_t start = 0; start < trees_.size(); start += Group) {
      const auto* batch = trees_.data() + start;
      std::array<std::uint32_t, Group> index{};
      std::array<unsigned, Group> exits{};
      unsigned active = 0;
      for (unsigned j = 0;
           j < std::min<std::size_t>(Group, trees_.size() - start); ++j) {
        if (batch[j].tree.leaf_count() == 1) {
          out[start + j] = 0;
        } else {
          active |= 1u << j;
        }
      }
      while (active) {
        // Issue independent matches before following any dependent edge.
        for (unsigned j = 0; j < Group; ++j) {
          if (active & (1u << j)) {
            exits[j] = match(Access::get(batch[j].tree, index[j]), input);
          }
        }
        for (unsigned j = 0; j < Group && j < out.size() - start; ++j) {
          if (!(active & (1u << j))) {
            continue;
          }
          const auto& tile = Access::get(batch[j].tree, index[j]);
          const auto exit = exits[j];
          if (tile.children & exit) {
            index[j] =
                tile.first_child + std::popcount(tile.children & (exit - 1));
          } else {
            const auto leaf = tile.first_leaf +
                              std::popcount(Access::leaves(tile) & (exit - 1));
            out[start + j] = ids_[batch[j].base + leaf];
            active &= ~(1u << j);
          }
        }
      }
    }
  }

 private:
  void check_batch(std::span<const T> rows,
                   std::size_t count,
                   std::size_t width,
                   std::span<std::uint32_t> out) const {
    if (width < width_ ||
        (count && (rows.size() / count != width ||
                   out.size() / count != trees_.size())) ||
        rows.size() != width * count || out.size() != trees_.size() * count) {
      throw std::invalid_argument("Invalid batch shape");
    }
  }
};
}  // namespace pixie::decision_tree
