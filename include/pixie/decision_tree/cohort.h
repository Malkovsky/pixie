#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "pixie/decision_tree/categorical.h"
#include "pixie/decision_tree/detail/cohort.h"
#include "pixie/decision_tree/detail/validate.h"

namespace pixie::decision_tree {

/// Select tile exits by propagating active samples, blending child exit IDs,
/// or eliminating paths that require a left turn at a right-going split.
enum class MicroKernel { TopDown, BottomUp, PathMask };

/// Scores mixed trees in source order. A connected tile holds at most K
/// physical byte digits (7, 15 or 31), including all digits of each split.
/// Kernel changes only exit selection, not partitioning or regrouping.
template <class T, unsigned K, MicroKernel Kernel = MicroKernel::TopDown>
class CohortForest {
  static_assert(std::is_same_v<T, float> || std::is_same_v<T, double>);
  static_assert(K == 7 || K == 15 || K == 31);
  static_assert(Kernel == MicroKernel::TopDown ||
                Kernel == MicroKernel::BottomUp ||
                Kernel == MicroKernel::PathMask);
  using Column = detail::cohort::Column<T>;
  using Predicate = detail::cohort::Predicate;
  using Plane = detail::cohort::Plane;
  using Byte = detail::cohort::Byte;
  using Mask = detail::cohort::Mask;
  using Id = std::int32_t;
  using Tree = std::vector<MixedSplit<T>>;
  static constexpr unsigned lanes = detail::cohort::lanes;

  static_assert(lanes <= 64 && 256 % lanes == 0);
  static_assert(2 * K <= UINT8_MAX && K <= 32);
  struct BasicTile {
    std::uint32_t first;
    Byte count;
    Byte child[K][2];  // Local node or K + exit number.
    Id next[K + 1];    // Tile or complemented payload index.
  };
  struct PathTile : BasicTile {
    std::uint32_t left[K + 1];  // Local splits requiring a left turn per exit.
  };
  using Tile =
      std::conditional_t<Kernel == MicroKernel::PathMask, PathTile, BasicTile>;
  std::vector<Column> columns_;
  std::vector<detail::cohort::Bitmap> maps_;
  std::vector<Predicate> tests_;
  std::vector<Tile> tiles_;
  std::vector<Id> roots_;
  std::vector<double> values_;
  std::size_t width_ = 0, planes_ = 0;

  void encode(std::span<const T> rows,
              unsigned n,
              std::size_t width,
              Plane* bins) const {
    for (const auto& c : columns_) {
      for (unsigned i = 0; i < n; ++i) {
        auto code = c.encode(rows[i * width + c.source]);
        for (unsigned j = c.digits; j; --j) {
          bins[j - 1][i] = Byte(code);
          code >>= 8;
        }
      }
      bins += c.digits;
    }
  }

  struct Node {
    Predicate test;
    double weight = 0;
    unsigned live = 0;
  };

  // Count vector batches independently in each cohort. Only touch nodes
  // actually visited, even when the profile is sparse in a large tree.
  void profile_nodes(const std::vector<Tree>& trees,
                     std::vector<Node>& nodes,
                     std::span<const T> profile,
                     std::size_t width) const {
    std::vector<Plane> bins(planes_);
    std::vector<Node*> touched;
    while (!profile.empty()) {
      unsigned n = std::min<std::size_t>(256, profile.size() / width);
      encode(profile, n, width, bins.data());
      std::size_t base = 0;
      for (const auto& tree : trees) {
        if (tree.empty()) {
          continue;
        }
        for (unsigned i = 0; i < n; ++i) {
          Id id = 0;
          while (id >= 0) {
            auto& node = nodes[base + id];
            if (!node.live++) {
              touched.push_back(&node);
            }
            auto& s = tree[id].split;
            id = node.test.right(bins.data(), i, maps_.data()) ? s.right
                                                               : s.left;
          }
        }
        base += tree.size();
      }
      for (auto node : touched) {
        node->weight += (node->live + lanes - 1) / lanes;
        node->live = 0;
      }
      touched.clear();
      profile = profile.subspan(n * width);
    }
  }

  void build(const Tree& tree, std::span<Node> nodes, Id base, bool uniform) {
    if (tree.empty()) {
      roots_.push_back(~base);
      return;
    }
    std::vector<Id> order{0};
    for (std::size_t i = 0; i < order.size(); ++i) {
      auto& s = tree[order[i]].split;
      if (s.left >= 0) {
        order.push_back(s.left);
      }
      if (s.right >= 0) {
        order.push_back(s.right);
      }
    }
    // cost[b] excludes the current tile's charge. A budget too small
    // to absorb this node starts a new tile, charged once at its root.
    struct Plan {
      double cost[K + 1];
      Byte left[K + 1];
    };
    std::vector<Plan> plans(tree.size());
    auto cost = [&](Id id, unsigned b) {
      return id < 0 ? 0. : plans[id].cost[b];
    };
    auto weight = [&](Id id) { return id < 0 ? 1. : nodes[id].weight; };
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
      Id id = *it;
      auto& s = tree[id].split;
      auto& p = plans[id];
      if (uniform) {
        nodes[id].weight = weight(s.left) + weight(s.right);
      }
      unsigned d = nodes[id].test.digits;
      for (unsigned b = d; b <= K; ++b) {
        p.cost[b] = cost(s.left, 0) + cost(s.right, b - d);
        for (unsigned l = 1; l <= b - d; ++l) {
          double v = cost(s.left, l) + cost(s.right, b - d - l);
          if (v < p.cost[b]) {
            p.cost[b] = v;
            p.left[b] = l;
          }
        }
      }
      std::fill_n(p.cost, d, p.cost[K] + nodes[id].weight);
    }

    roots_.push_back(Id(tiles_.size()));
    order.resize(1);
    for (std::size_t t = 0; t < order.size(); ++t) {
      Tile tile{};
      tile.first = tests_.size();
      unsigned exits = 0;
      // Recursion stops at a tile boundary (depth at most K).
      auto emit = [&](auto& self, Id id, unsigned b,
                      std::uint32_t path) -> Byte {
        if (id < 0 || b < nodes[id].test.digits) {
          if constexpr (Kernel == MicroKernel::PathMask) {
            tile.left[exits] = path;
          }
          if (id < 0) {
            tile.next[exits] = ~(base + (~id));
          } else {
            tile.next[exits] = roots_.back() + Id(order.size());
            order.push_back(id);
          }
          return K + exits++;
        }
        Byte local = tile.count++;
        tests_.push_back(nodes[id].test);
        auto& s = tree[id].split;
        unsigned l = plans[id].left[b];
        auto left = path;
        if constexpr (Kernel == MicroKernel::PathMask) {
          left |= std::uint32_t{1} << local;
        }
        tile.child[local][0] = self(self, s.left, l, left);
        tile.child[local][1] =
            self(self, s.right, b - nodes[id].test.digits - l, path);
        return local;
      };
      emit(emit, order[t], K, 0);
      tiles_.push_back(tile);
    }
  }

  double single(Id id, unsigned row, const Plane* bins) const {
    while (id >= 0) {
      auto& tile = tiles_[id];
      unsigned i = 0;
      while (i < K) {
        bool right = tests_[tile.first + i].right(bins, row, maps_.data());
        i = tile.child[i][right];
      }
      id = tile.next[i - K];
    }
    return values_[~id];
  }

  void score(Id root, unsigned n, const Plane* bins, double* out) const {
    if (root < 0) {
      for (unsigned i = 0; i < n; ++i) {
        out[i] += values_[~root];
      }
      return;
    }
    // Pending groups own disjoint slices of indices. The root alone has
    // implicit consecutive indices and can load whole digit planes directly.
    struct Group {
      Id tile;
      unsigned begin, size;
    };
    Group pending[256];
    Byte indices[256], compact[256];
    pending[0] = {root, 0, n};
    unsigned top = 1;
    while (top) {
      auto [id, begin, size] = pending[--top];
      const Byte* rows = id == root ? nullptr : indices + begin;
      if (size <= 4) {
        for (unsigned i = 0; i < size; ++i) {
          unsigned r = rows ? rows[i] : i;
          out[r] += single(id, r, bins);
        }
        continue;
      }
      auto& tile = tiles_[id];
      Mask exits[K + 1][256 / lanes];
      unsigned batches = 0;
      std::array<Mask, Kernel == MicroKernel::TopDown ? 2 * K + 1 : 0> live{};
      for (unsigned start = 0; start < size; start += lanes) {
        unsigned len = std::min(lanes, size - start);
        const Mask valid = UINT64_MAX >> (64 - len);
        auto rights = [&](unsigned i, Mask active) {
          return tests_[tile.first + i].rights(
              bins, rows ? rows + start : nullptr, start, len, active,
              maps_.data());
        };
        if constexpr (Kernel == MicroKernel::TopDown) {
          live[0] = valid;
          for (unsigned i = 0; i < tile.count; ++i) {
            auto active = live[i];
            Mask right = active ? rights(i, active) : 0;
            live[tile.child[i][0]] = active ^ right;
            live[tile.child[i][1]] = right;
          }
          for (unsigned e = 0; e <= tile.count; ++e) {
            exits[e][batches] = live[K + e];
          }
        } else if constexpr (Kernel == MicroKernel::BottomUp) {
          using Ids = detail::cohort::ExitIds;
          Ids result[K];
          auto child = [&](Byte c) {
            return c < K ? result[c] : Ids::Broadcast(c - K);
          };
          // Reverse preorder resolves both children before their parent.
          unsigned i = tile.count;
          do {
            --i;
            result[i] = Ids::Blend(rights(i, valid), child(tile.child[i][0]),
                                   child(tile.child[i][1]));
          } while (i);
          for (unsigned e = 0; e <= tile.count; ++e) {
            exits[e][batches] = valid & result[0].matches(e);
          }
        } else {
          Mask right[K];
          for (unsigned i = 0; i < tile.count; ++i) {
            right[i] = rights(i, valid);
          }
          // Every exit before the true one diverges left at a right turn.
          // Thus the first survivor wins without testing right ancestors.
          Mask remaining = valid;
          for (unsigned e = 0; e <= tile.count; ++e) {
            Mask selected = remaining;
            for (auto path = tile.left[e]; path; path &= path - 1) {
              selected &= ~right[std::countr_zero(path)];
            }
            exits[e][batches] = selected;
            remaining ^= selected;
          }
        }
        ++batches;
      }
      unsigned used = 0;
      for (unsigned e = 0; e <= tile.count; ++e) {
        unsigned first = used;
        Id next = tile.next[e];
        for (unsigned b = 0; b < batches; ++b) {
          for (Mask m = exits[e][b]; m; m &= m - 1) {
            unsigned i = b * lanes + std::countr_zero(m);
            Byte r = rows ? rows[i] : Byte(i);
            if (next < 0) {
              out[r] += values_[~next];
            } else {
              compact[used++] = r;
            }
          }
        }
        if (used > first) {
          pending[top++] = {next, begin + first, used - first};
        }
      }
      std::copy_n(compact, used, indices + begin);
    }
  }

 public:
  /// Owns the model and payloads (one double per original leaf ID). A
  /// nonempty row-major profile must have complete rows covering all features.
  /// Empty profiles weight leaves uniformly. Throws invalid_argument for bad
  /// shapes, topology, UINT32_MAX features or NaN numeric thresholds, and
  /// length_error above INT32_MAX total leaves or UINT32_MAX digit planes.
  CohortForest(const std::vector<Tree>& trees,
               const std::vector<std::vector<double>>& values,
               std::span<const T> profile = {},
               std::size_t profile_width = 0) {
    if (trees.size() != values.size()) {
      throw std::invalid_argument("Mismatched tree and payload counts");
    }
    std::map<std::pair<std::uint32_t, bool>, std::size_t> index;
    std::size_t leaves = 0;
    for (std::size_t i = 0; i < trees.size(); ++i) {
      if (values[i].size() != trees[i].size() + 1) {
        throw std::invalid_argument("Wrong leaf value count");
      }
      if (values[i].size() > INT32_MAX - leaves) {
        throw std::length_error("Too many leaves");
      }
      leaves += values[i].size();
      std::vector<NumericSplit<T>> splits;
      for (auto& [s, ids] : trees[i]) {
        if (s.feature == UINT32_MAX) {
          throw std::invalid_argument("Invalid feature");
        }
        splits.push_back(s);
        if (!ids.empty()) {
          splits.back().threshold = 0;
        }
        auto [it, added] =
            index.try_emplace({s.feature, ids.empty()}, columns_.size());
        if (added) {
          columns_.push_back({{}, {}, s.feature, 0});
        }
        auto& c = columns_[it->second];
        if (ids.empty()) {
          c.cuts.emplace_back(s.threshold, !s.strict);
        } else {
          c.ids.insert(c.ids.end(), ids.begin(), ids.end());
        }
      }
      width_ = std::max(width_, detail::Validate<std::uint32_t, T>(splits, {}));
    }
    if (!profile.empty() && (!profile_width || profile_width < width_ ||
                             profile.size() % profile_width)) {
      throw std::invalid_argument("Invalid profile shape");
    }
    std::vector<std::uint32_t> offsets;
    for (auto& c : columns_) {
      c.prepare();
      if (!c.digits || c.digits > K || c.digits > sizeof(Mask)) {
        throw std::length_error("NumericSplit exceeds tile or key capacity");
      }
      if (c.digits > UINT32_MAX - planes_) {
        throw std::length_error("Too many digit planes");
      }
      offsets.push_back(planes_);
      planes_ += c.digits;
    }
    std::vector<Node> nodes;
    nodes.reserve(leaves - trees.size());
    for (auto& tree : trees) {
      for (auto& [s, ids] : tree) {
        auto j = index.at({s.feature, ids.empty()});
        auto& c = columns_[j];
        Predicate test{offsets[j], Byte(c.digits), !ids.empty(), s.nan_right,
                       0};
        if (ids.empty()) {
          typename Column::Cut cut{s.threshold, !s.strict};
          test.key = std::lower_bound(c.cuts.begin(), c.cuts.end(), cut) -
                     c.cuts.begin();
        } else {
          std::vector<Mask> ranks;
          ranks.reserve(ids.size());
          for (auto id : ids) {
            ranks.push_back(c.category(id));
          }
          std::sort(ranks.begin(), ranks.end());
          test.key = maps_.size();
          maps_.emplace_back();
          detail::cohort::BuildBitmap(maps_, test.key, ranks,
                                      8 * (c.digits - 1));
        }
        nodes.push_back({test});
      }
    }
    if (!profile.empty()) {
      profile_nodes(trees, nodes, profile, profile_width);
    }
    tests_.reserve(nodes.size());
    values_.reserve(leaves);
    roots_.reserve(trees.size());
    for (std::size_t i = 0; i < trees.size(); ++i) {
      build(trees[i], std::span(nodes).subspan(tests_.size(), trees[i].size()),
            Id(values_.size()), profile.empty());
      values_.insert(values_.end(), values[i].begin(), values[i].end());
    }
    maps_.shrink_to_fit();
    tiles_.shrink_to_fit();
  }

  /// Owned buffer bytes including spare capacity, excluding sizeof(*this).
  std::size_t size_bytes() const noexcept {
    auto bytes = [](const auto& v) { return v.capacity() * sizeof(v[0]); };
    auto total = bytes(columns_) + bytes(maps_) + bytes(tests_) +
                 bytes(tiles_) + bytes(roots_) + bytes(values_);
    for (auto& c : columns_) {
      total += bytes(c.cuts) + bytes(c.ids);
    }
    return total;
  }

  /// Overwrites out[0,count) with tree-order sums. Rows and output must not
  /// overlap. Throws invalid_argument unless rows has count * width elements,
  /// out has count elements and width covers every referenced feature.
  void evaluate(std::span<const T> rows,
                std::size_t count,
                std::size_t width,
                std::span<double> out) const {
    if (width < width_ || count != out.size() ||
        (width && count > rows.size() / width) ||
        count * width != rows.size()) {
      throw std::invalid_argument("Invalid evaluation shape");
    }
    if (!count) {
      return;
    }
    std::vector<Plane> bins(planes_);
    while (count) {
      unsigned n = std::min<std::size_t>(256, count);
      encode(rows, n, width, bins.data());
      std::fill_n(out.data(), n, 0.);
      for (auto root : roots_) {
        score(root, n, bins.data(), out.data());
      }
      rows = rows.subspan(n * width);
      out = out.subspan(n);
      count -= n;
    }
  }
};

}  // namespace pixie::decision_tree
