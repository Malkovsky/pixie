#pragma once

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#if defined(__AVX2__) || defined(__AVX512BW__)
#include <immintrin.h>
#elif defined(__aarch64__) && defined(__ARM_NEON)
#include <arm_neon.h>
#endif

#include "pixie/decision_tree/detail/bottom_up.h"
#include "pixie/decision_tree/detail/partition.h"

namespace pixie::decision_tree::detail {

/// Bottom-up scorer for connected tiles of up to 31 splits.
/// Each six-byte instruction selects a byte exit ID across a group of rows.
template <class T>
class PackedBottomForest {
  using Core = BottomUpForest<T>;
  using Byte = std::uint8_t;
  static constexpr unsigned kLeaves = Core::kLeaves;
  static constexpr unsigned kInterleave = 8;
  struct Tile {
    std::size_t op, first_child;
    unsigned children;
  };
  std::vector<std::size_t> roots_;
  std::vector<Tile> tiles_;
  Core core_;
  // Nonnegative children are tree-relative instructions. Negative children
  // complement the tile-relative payload slot, including continuation holes.
  struct Step {
    std::int16_t child[2];
    std::uint16_t cut, column;
  };
  std::vector<Step> steps_;

  std::size_t tile_end(std::size_t tree) const {
    return tree + 1 < roots_.size() ? roots_[tree + 1] : tiles_.size();
  }

  // A flat numerical bitmap starts with the inclusive rank prefix, followed
  // by at least one zero interval and a separate NaN bit.
  unsigned flat_cut(const typename Core::Op& op) const {
    unsigned cut = 0;
    while (core_.matches(op, cut + 1)) {
      ++cut;
    }
    return cut;
  }

 public:
  /// Compiles mixed splits and double payloads supplied in source leaf ID
  /// order. Throws invalid_argument for malformed trees, mismatched sizes,
  /// UINT32_MAX features or NaN numerical cuts. The BottomUpForest length_error
  /// limits apply to columns and 24-bit offsets, but not tree leaf counts.
  PackedBottomForest(std::span<const std::vector<MixedSplit<T>>> trees,
                     std::span<const std::vector<double>> values)
      : core_(compile(trees, values)) {}

  bool hierarchical() const noexcept { return core_.hierarchical_; }

  /// Optional numerical traversal index for forests with continuation tiles.
  /// Leave the packed program in charge if any offset or cut would overflow.
  void index_short_batches() {
    if (!steps_.empty() || tiles_.size() == roots_.size() ||
        roots_.size() < kInterleave ||
        core_.ops_.size() > (16u << 20) / sizeof(Step)) {
      return;
    }
    for (const auto& col : core_.columns_) {
      if (col.cuts.empty() || col.cuts.size() > UINT16_MAX) {
        return;
      }
    }
    for (std::size_t i = 0; i < roots_.size(); ++i) {
      // Each tile has fewer instructions than payload slots, so the slot
      // bound also covers every nonnegative instruction offset.
      if (tile_end(i) - roots_[i] > (INT16_MAX + 1u) / kLeaves) {
        return;
      }
    }
    steps_.reserve(core_.ops_.size());
    for (std::size_t i = 0; i < roots_.size(); ++i) {
      const auto root = roots_[i];
      const auto end = tile_end(i);
      for (auto j = root; j < end; ++j) {
        const auto& tile = tiles_[j];
        const auto count = core_.trees_[j].count;
        auto child = [&](unsigned id) -> std::int16_t {
          if (id >= kLeaves) {
            return tile.op - tiles_[root].op + count - 1 - (id - kLeaves);
          }
          if (id < tile.children) {
            return tiles_[tile.first_child + id].op - tiles_[root].op;
          }
          return ~int((j - root) * kLeaves + id);
        };
        for (auto n = count; n > 0; --n) {
          const auto& op = core_.ops_[tile.op + n - 1];
          const auto& col = core_.columns_[op.index()];
          auto& step = steps_.emplace_back();
          step.child[0] = child(op.left);
          step.child[1] = child(op.right);
          step.column = op.index();
          if (core_.hierarchical_) {
            const auto pred = core_.predicate(op);
            step.cut = pred.key;
            step.column += pred.nan_right * Core::kColumns;
          } else {
            step.cut = flat_cut(op);
            if (!core_.matches(op, col.extent - 1)) {
              step.column += Core::kColumns;
            }
          }
        }
      }
    }
  }

  /// Owned buffer capacity including tile routing, instructions and payloads.
  [[nodiscard]] std::size_t size_bytes() const noexcept {
    return core_.size_bytes() + roots_.capacity() * sizeof(std::size_t) +
           tiles_.capacity() * sizeof(Tile) + steps_.capacity() * sizeof(Step);
  }

  /// Returns independent, prediction-equivalent trees and payloads in forest
  /// order. Split and leaf IDs may change. Category sets are sorted and unique;
  /// unused categorical threshold and flags are zero.
  [[nodiscard]] std::pair<std::vector<std::vector<MixedSplit<T>>>,
                          std::vector<std::vector<double>>>
  export_model() const {
    std::vector<std::vector<MixedSplit<T>>> trees(roots_.size());
    std::vector<std::vector<double>> values(roots_.size());
    for (std::size_t i = 0; i < roots_.size(); ++i) {
      const auto root = roots_[i];
      const auto end = tile_end(i);
      const auto base = tiles_[root].op;
      const auto count =
          tiles_[end - 1].op + core_.trees_[end - 1].count - base;
      trees[i].reserve(count);
      values[i].reserve(count + 1);
      // Reverse postorder within each tile puts its root at its relative
      // instruction offset. Continuations can then link forward directly.
      for (auto j = root; j < end; ++j) {
        const auto& tile = tiles_[j];
        const auto& tree = core_.trees_[j];
        const auto first_leaf = values[i].size();
        values[i].insert(values[i].end(), tree.values + tile.children,
                         tree.values + tree.count + 1);
        auto child = [&](unsigned id) -> std::int32_t {
          if (id >= kLeaves) {
            return tile.op - base + tree.count - 1 - (id - kLeaves);
          }
          if (id < tile.children) {
            return tiles_[tile.first_child + id].op - base;
          }
          return ~std::int32_t(first_leaf + id - tile.children);
        };
        for (unsigned n = tree.count; n > 0; --n) {
          const auto& op = core_.ops_[tile.op + n - 1];
          const auto& col = core_.columns_[op.index()];
          auto& [split, ids] = trees[i].emplace_back();
          split = {col.source, T{}, child(op.left), child(op.right)};
          if (core_.hierarchical_) {
            const auto pred = core_.predicate(op);
            if (pred.categorical) {
              // Children follow occupied bits in ascending order. Walking
              // just those prefixes avoids scanning the column per split.
              auto visit = [&](auto&& self, std::size_t node, unsigned digits,
                               std::uint64_t prefix) -> void {
                const auto& map = core_.maps_[node];
                auto child_node = map.base;
                for (unsigned w = 0; w < 4; ++w) {
                  for (auto bits = map.bits[w]; bits; bits &= bits - 1) {
                    const auto key =
                        (prefix << 8) | (64 * w + std::countr_zero(bits));
                    if (digits > 1) {
                      self(self, child_node++, digits - 1, key);
                    } else if (key == col.ids.size() + 1) {
                      split.category_nan_left = true;
                    } else {
                      ids.push_back(col.ids[key - 1]);
                    }
                  }
                }
              };
              visit(visit, pred.key, pred.digits, 0);
            } else {
              split.threshold = col.cuts[pred.key].first;
              split.strict = !col.cuts[pred.key].second;
              split.nan_right = pred.nan_right;
            }
          } else if (col.cuts.empty()) {
            split.category_nan_left =
                col.nan_bin && core_.matches(op, col.extent - 1);
            for (unsigned id = 0; id < col.extent - col.nan_bin; ++id) {
              if (core_.matches(op, id)) {
                ids.push_back(col.ids.empty() ? id : col.ids[id]);
              }
            }
          } else {
            const auto cut = flat_cut(op);
            split.threshold = col.cuts[cut].first;
            split.strict = !col.cuts[cut].second;
            split.nan_right = !core_.matches(op, col.extent - 1);
          }
        }
      }
    }
    return {std::move(trees), std::move(values)};
  }

  /// Writes selected payloads for trees [0,out.size()) without allocation.
  /// Spans must not overlap. Throws invalid_argument if row omits a source or
  /// out.size() exceeds the number of trees. Hierarchical digit planes
  /// use the same stack space as in BottomUpForest::evaluate().
  void contributions(std::span<const T> row, std::span<double> out) const {
    if (row.size() < core_.width_ || out.size() > roots_.size()) {
      throw std::invalid_argument("Invalid packed contribution dimensions");
    }
    if (core_.hierarchical_) {
      typename Core::Plane bins[Core::kPlanes];
      core_.encode_planes(row.data(), 1, row.size(), bins);
      for (std::size_t i = 0; i < out.size(); ++i) {
        out[i] = payload(roots_[i], bins);
      }
      return;
    }
    unsigned ranks[Core::kColumns];
    core_.encode_row(row, ranks);
    for (std::size_t i = 0; i < out.size(); ++i) {
      out[i] = payload(roots_[i], ranks);
    }
  }

  /// Writes raw sums in tree order (zero for an empty forest). Spans must not
  /// overlap and are only borrowed for this call. Throws invalid_argument if
  /// width omits a source, rows.size() != count * width or out.size() != count.
  void evaluate(std::span<const T> rows,
                std::size_t count,
                std::size_t width,
                std::span<double> out) const {
    evaluate_range(rows, count, width, out, 0, roots_.size());
  }

  /// As evaluate(), summing only trees [first, last) without allocation.
  /// Width must still cover the forest. Throws invalid_argument for reversed
  /// or out-of-bounds ranges. Empty ranges write zeros.
  void evaluate_range(std::span<const T> rows,
                      std::size_t count,
                      std::size_t width,
                      std::span<double> out,
                      std::size_t first,
                      std::size_t last) const {
    if (first > last || last > roots_.size()) {
      throw std::invalid_argument("Invalid packed tree range");
    }
    // With no continuation edges the compiled tiles form one dense program.
    if (tiles_.size() == roots_.size()) {
      const auto trees = std::span(core_.trees_).subspan(first, last - first);
      const auto offset = first == last ? 0 : tiles_[first].op;
      core_.evaluate_program(rows, count, width, out,
                             {trees, core_.ops_.data() + offset});
      return;
    }
    if (width < core_.width_ || out.size() != count ||
        (count && width > rows.size() / count) ||
        rows.size() != count * width) {
      throw std::invalid_argument("Invalid packed bottom-up batch dimensions");
    }
    if (!steps_.empty() && first == 0 && last == roots_.size()) {
#if defined(__aarch64__) && defined(__ARM_NEON)
      // On wide OoO ARM64 cores, 8-tree top-down interleaving with NEON
      // HybridSearch quantization beats multi-tile bottom-up on deep trees.
      if (count >= 16 && steps_.size() >= 128 * roots_.size()) {
        interleaved_neon_batch(rows, count, width, out);
        return;
      }
#endif
      if (count <= 8) {
        for (auto& sum : out) {
          sum = interleaved(rows.first(width));
          rows = rows.subspan(width);
        }
        return;
      }
    }
    std::fill(out.begin(), out.end(), 0.0);
    if (first == last) {
      return;
    }
    const auto roots = std::span(roots_).subspan(first, last - first);
    if (core_.hierarchical_) {
      if (count < 4) {
        typename Core::Plane bins[Core::kPlanes];
        for (std::size_t i = 0; i < count; ++i) {
          core_.encode_planes(rows.data() + i * width, 1, width, bins);
          for (auto root : roots) {
            out[i] += payload(root, bins);
          }
        }
        return;
      }
      core_.hierarchical_blocks(
          rows, width, out, [&](auto select, double* dst, std::uint64_t live) {
            struct Group {
              std::size_t tile;
              std::uint64_t active;
            };
            Group stack[detail::cohort::lanes];
            for (auto root : roots) {
              unsigned top = 0;
              stack[top++] = {root, live};
              while (top) {
                const auto [index, active] = stack[--top];
                const auto& tile = tiles_[index];
                const auto& tree = core_.trees_[index];
                const auto ids =
                    select(core_.ops_.data() + tile.op, tree.count, active);
                auto terminal = active;
                if (tile.children) {
                  Byte exits[detail::cohort::lanes];
                  std::memcpy(exits, &ids.ids, sizeof(exits));
                  for (auto remaining = active; remaining;) {
                    const auto id = exits[std::countr_zero(remaining)];
                    const auto group = remaining & ids.matches(id);
                    if (id < tile.children) {
                      stack[top++] = {tile.first_child + id, group};
                      terminal ^= group;
                    }
                    remaining ^= group;
                  }
                }
                if (terminal) {
                  Core::template accumulate<true>(ids, tree.values, dst,
                                                  terminal);
                }
              }
            }
          });
      return;
    }
#if defined(__aarch64__) && defined(__ARM_NEON)
    if (count >= 4) {
      if (core_.wide_) {
        blocks_neon<true>(rows, width, out, roots);
      } else {
        blocks_neon<false>(rows, width, out, roots);
      }
      return;
    }
#elif defined(__AVX2__) || (defined(__AVX512BW__) && defined(__AVX512VBMI__))
    if (count >= 4) {
      if (core_.wide_) {
        blocks<true>(rows, width, out, roots);
      } else {
        blocks<false>(rows, width, out, roots);
      }
      return;
    }
#endif
    for (std::size_t i = 0; i < count; ++i) {
      unsigned ranks[Core::kColumns];
      core_.encode_row(rows.subspan(i * width, width), ranks);
      for (auto root : roots) {
        out[i] += payload(root, ranks);
      }
    }
  }

 private:
  double interleaved_ranks(const unsigned* ranks) const {
    double sum = 0;
    constexpr unsigned lanes = kInterleave;
    for (std::size_t i = 0; i < roots_.size(); i += lanes) {
      const auto live = std::min<std::size_t>(lanes, roots_.size() - i);
      const Step* base[lanes];
      int pos[lanes];
      for (unsigned j = 0; j < lanes; ++j) {
        const auto root = roots_[i + std::min<std::size_t>(j, live - 1)];
        base[j] = steps_.data() + tiles_[root].op;
        pos[j] = core_.trees_[root].count ? 0 : -1;
      }
      bool more;
      do {
        more = false;
        for (unsigned j = 0; j < lanes; ++j) {
          if (pos[j] >= 0) {
            const auto& step = base[j][pos[j]];
            pos[j] = step.child[ranks[step.column] > step.cut];
            more |= pos[j] >= 0;
          }
        }
      } while (more);
      for (unsigned j = 0; j < live; ++j) {
        const unsigned slot = ~pos[j];
        sum +=
            core_.trees_[roots_[i + j] + slot / kLeaves].values[slot % kLeaves];
      }
    }
    return sum;
  }

  double interleaved(std::span<const T> row) const {
    // Two copies let NaNs select either child without a per-node branch.
    unsigned ranks[2 * Core::kColumns];
    for (std::size_t j = 0; j < core_.columns_.size(); ++j) {
      const auto& col = core_.columns_[j];
      const auto rank = col.rank(row[col.source]);
      ranks[j] = rank > col.cuts.size() ? 0 : rank;
      ranks[j + Core::kColumns] = rank;
    }
    return interleaved_ranks(ranks);
  }

#if defined(__aarch64__) && defined(__ARM_NEON)
  void interleaved_neon_batch(std::span<const T> rows,
                              std::size_t count,
                              std::size_t width,
                              std::span<double> out) const {
    std::size_t pos = 0;
    for (const unsigned chunk : {64u, 32u, 16u}) {
      for (; count - pos >= chunk; pos += chunk) {
        alignas(64) Byte fast_ranks[Core::kColumns][64];
        for (std::size_t j = 0; j < core_.columns_.size(); ++j) {
          const auto& col = core_.columns_[j];
          if (!col.search.empty()) {
            col.search.encode_n(rows.data() + pos * width + col.source, width,
                                fast_ranks[j], chunk);
          }
        }
        for (unsigned r = 0; r < chunk; ++r) {
          unsigned ranks[2 * Core::kColumns];
          const auto* row = rows.data() + (pos + r) * width;
          for (std::size_t j = 0; j < core_.columns_.size(); ++j) {
            const auto& col = core_.columns_[j];
            const unsigned rank = col.search.empty() ? col.rank(row[col.source])
                                                     : fast_ranks[j][r];
            ranks[j] = rank > col.cuts.size() ? 0 : rank;
            ranks[j + Core::kColumns] = rank;
          }
          out[pos + r] = interleaved_ranks(ranks);
        }
      }
    }
    for (; pos < count; ++pos) {
      out[pos] = interleaved(rows.subspan(pos * width, width));
    }
  }
#endif

  template <class Rank>
  double payload(std::size_t index, const Rank* ranks) const {
    for (;;) {
      const auto& tile = tiles_[index];
      const auto& tree = core_.trees_[index];
      const unsigned id =
          core_.select_scalar(core_.ops_.data() + tile.op, tree.count, ranks);
      if (id >= tile.children) {
        return tree.values[id];
      }
      index = tile.first_child + id;
    }
  }

  Core compile(std::span<const std::vector<MixedSplit<T>>> trees,
               std::span<const std::vector<double>> values) {
    if (trees.size() != values.size()) {
      throw std::invalid_argument("Mismatched tree and payload counts");
    }
    // Build local trees so all tiles share one column table and bitmap pool.
    std::vector<std::vector<MixedSplit<T>>> local;
    std::vector<std::vector<double>> payloads;
    std::size_t op = 0;
    roots_.reserve(trees.size());
    if (std::all_of(trees.begin(), trees.end(),
                    [](const auto& tree) { return tree.size() < kLeaves; })) {
      tiles_.reserve(trees.size());
      for (const auto& tree : trees) {
        roots_.push_back(tiles_.size());
        tiles_.push_back({op, 0, 0});
        op += tree.size();
      }
      return Core(trees, values);
    }
    for (std::size_t i = 0; i < trees.size(); ++i) {
      const auto& tree = trees[i];
      const auto root = tiles_.size();
      roots_.push_back(root);
      if (tree.size() < kLeaves) {
        tiles_.push_back({op, 0, 0});
        local.push_back(tree);
        payloads.push_back(values[i]);
        op += tree.size();
        continue;
      }
      if (values[i].size() != tree.size() + 1) {
        throw std::invalid_argument("Wrong leaf value count");
      }
      std::vector<NumericSplit<T>> splits;
      splits.reserve(tree.size());
      for (const auto& [s, ids] : tree) {
        splits.push_back(s);
        if (!ids.empty()) {
          splits.back().threshold = 0;
        }
      }
      Validate<T>(splits);
      const auto [choices, count] = partition_tiles<31, T>(splits);
      std::vector<std::int32_t> pending{0};
      pending.reserve(count);
      for (std::size_t j = 0; j < pending.size(); ++j) {
        const unsigned n = choices[pending[j]][0];
        auto& tile = tiles_.emplace_back(Tile{op, root + pending.size(), 0});
        auto& nodes = local.emplace_back();
        nodes.reserve(n);
        auto& leaves = payloads.emplace_back(n + 1);
        unsigned end = n + 1;
        // Child tiles occupy consecutive indices in queue order. Allocate
        // continuation IDs from the front and terminal IDs from the back.
        // Recursion never crosses a tile boundary.
        auto emit = [&](auto&& self, int node, unsigned size) -> int {
          if (!size) {
            if (node < 0) {
              leaves[--end] = values[i][~node];
              return ~int(end);
            }
            pending.push_back(node);
            return ~int(tile.children++);
          }
          const int id = nodes.size();
          nodes.push_back(tree[node]);
          const auto left = choices[node][size];
          nodes[id].split.left = self(self, splits[node].left, left);
          nodes[id].split.right =
              self(self, splits[node].right, size - left - 1);
          return id;
        };
        emit(emit, pending[j], n);
        op += n;
      }
    }
    tiles_.shrink_to_fit();
    return Core(local, payloads);
  }

#if defined(__AVX2__) || (defined(__AVX512BW__) && defined(__AVX512VBMI__))
#if defined(__AVX512BW__) && defined(__AVX512VBMI__)
  using Vec = __m512i;
  using Mask = std::uint64_t;
#else
  using Vec = __m256i;
  using Mask = std::uint32_t;
#endif
  static constexpr unsigned kRows = sizeof(Vec);

  template <bool Wide>
  void blocks(std::span<const T> rows,
              std::size_t width,
              std::span<double> out,
              std::span<const std::size_t> roots) const {
    Vec slots[2 * kLeaves - 1][1];
    for (unsigned i = 0; i < kLeaves; ++i) {
      std::memset(slots[i], i, kRows);
    }
    struct Group {
      std::size_t tile;
      Mask active;
    };
    // Live groups are disjoint nonempty row masks, even for deep spines.
    Group stack[kRows];
    for (std::size_t pos = 0; pos < out.size(); pos += kRows) {
      const unsigned lanes = std::min<std::size_t>(kRows, out.size() - pos);
      double tail[kRows]{};
      auto* dst = lanes == kRows ? out.data() + pos : tail;
#if defined(__AVX512BW__) && defined(__AVX512VBMI__)
      typename Core::Input input[Core::kColumns][1];
#else
      typename Core::template Input256<Wide> input[Core::kColumns][1];
#endif
      for (std::size_t j = 0; j < core_.columns_.size(); ++j) {
        const auto& col = core_.columns_[j];
        const auto* x = rows.data() + pos * width + col.source;
#if defined(__AVX512BW__) && defined(__AVX512VBMI__)
        input[j][0] = Core::encode512(col, x, width, lanes);
#else
        input[j][0] = Core::template encode<Wide>(col, x, width, lanes);
#endif
      }
      for (auto root : roots) {
        unsigned top = 0;
        stack[top++] = {root, ~Mask{0} >> (kRows - lanes)};
        while (top) {
          const auto [index, active] = stack[--top];
          const auto& tile = tiles_[index];
          const auto& tree = core_.trees_[index];
          const auto* ops = core_.ops_.data() + tile.op;
#if defined(__AVX512BW__) && defined(__AVX512VBMI__)
          core_.template select512<Wide, 1>(ops, tree.count, input, slots);
#else
          core_.template select256<Wide, 1>(ops, tree.count, input, slots);
#endif
          const Vec ids = slots[tree.count ? kLeaves + tree.count - 1 : 0][0];
          Mask next = 0;
          if (tile.children) {
#if defined(__AVX512BW__) && defined(__AVX512VBMI__)
            next = active &
                   _mm512_cmplt_epi8_mask(ids, _mm512_set1_epi8(tile.children));
#else
            next = active & _mm256_movemask_epi8(_mm256_cmpgt_epi8(
                                _mm256_set1_epi8(tile.children), ids));
#endif
          }
          const Mask terminal = active ^ next;
          if (terminal) {
#if defined(__AVX512BW__) && defined(__AVX512VBMI__)
            const __m512d values[] = {_mm512_loadu_pd(tree.values),
                                      _mm512_loadu_pd(tree.values + 8),
                                      _mm512_loadu_pd(tree.values + 16),
                                      _mm512_loadu_pd(tree.values + 24)};
            Core::template add<0, true>(ids, values, dst, terminal);
#else
            Core::template add256<true>(ids, tree.values, dst, terminal);
#endif
          }
          // Keep the original lane positions, grouping only occupied exits.
          if (next) {
            Byte exits[kRows];
            std::memcpy(exits, &ids, kRows);
            while (next) {
              const Byte child = exits[std::countr_zero(next)];
#if defined(__AVX512BW__) && defined(__AVX512VBMI__)
              const Mask group =
                  next & _mm512_cmpeq_epi8_mask(ids, _mm512_set1_epi8(child));
#else
              const Mask group = next & _mm256_movemask_epi8(_mm256_cmpeq_epi8(
                                            ids, _mm256_set1_epi8(child)));
#endif
              stack[top++] = {tile.first_child + child, group};
              next ^= group;
            }
          }
        }
      }
      if (lanes < kRows) {
        std::copy_n(tail, lanes, out.data() + pos);
      }
    }
  }
#endif

#if defined(__aarch64__) && defined(__ARM_NEON)
  template <bool Wide>
  void score_neon_cohort(const typename Core::InputNeon (*in_g)[1],
                         const Byte (*raw_byte)[16],
                         const Byte (*raw_bit)[16],
                         uint8x16_t (*slots)[1],
                         unsigned lanes_g,
                         double* dst_g,
                         std::span<const std::size_t> roots) const {
    struct Group {
      std::size_t tile;
      std::uint16_t active;
    };
    Group stack[16];
    const std::uint16_t full_mask =
        static_cast<std::uint16_t>(0xffffu >> (16 - lanes_g));
    for (auto root : roots) {
      unsigned top = 0;
      stack[top++] = {root, full_mask};
      while (top) {
        const auto [index, active] = stack[--top];
        const auto& tile = tiles_[index];
        const auto& tree = core_.trees_[index];
        const auto* ops = core_.ops_.data() + tile.op;
        core_.template select_neon<Wide, 1>(ops, tree.count, in_g, slots);
        const uint8x16_t ids =
            slots[tree.count ? kLeaves + tree.count - 1 : 0][0];
        std::uint16_t next = 0;
        if (tile.children) {
          next = active & detail::cohort::NeonMoveMask16(
                              vcltq_u8(ids, vdupq_n_u8(tile.children)));
        }
        const std::uint16_t terminal = active ^ next;
        if (terminal) {
          Core::template add_neon<true>(ids, tree.values, dst_g, terminal);
        }
        if (next) {
          Byte exits[16];
          vst1q_u8(exits, ids);
          while (next) {
            const unsigned first_lane = std::countr_zero(next);
            const Byte child = exits[first_lane];
            const std::uint16_t group =
                next & detail::cohort::NeonMoveMask16(
                           vceqq_u8(ids, vdupq_n_u8(child)));
            next ^= group;
            if ((group & (group - 1)) == 0) {
              // Lone active sample in continuation subtree: walk directly.
              std::size_t cur = tile.first_child + child;
              for (;;) {
                const auto& ctile = tiles_[cur];
                const auto& ctree = core_.trees_[cur];
                const auto* cops = core_.ops_.data() + ctile.op;
                unsigned cid = ctree.count ? kLeaves + ctree.count - 1 : 0;
                while (cid >= kLeaves) {
                  const auto& cop = cops[cid - kLeaves];
                  const unsigned col_idx = cop.index();
                  const bool go_left =
                      (core_.pool_[cop.offset() +
                                   raw_byte[col_idx][first_lane]] &
                       raw_bit[col_idx][first_lane]) != 0;
                  cid = go_left ? cop.left : cop.right;
                }
                if (cid >= ctile.children) {
                  dst_g[first_lane] += ctree.values[cid];
                  break;
                }
                cur = ctile.first_child + cid;
              }
            } else {
              stack[top++] = {tile.first_child + child, group};
            }
          }
        }
      }
    }
  }

  template <bool Wide>
  void blocks_neon(std::span<const T> rows,
                   std::size_t width,
                   std::span<double> out,
                   std::span<const std::size_t> roots) const {
    uint8x16_t slots[2 * kLeaves - 1][1];
    for (unsigned i = 0; i < kLeaves; ++i) {
      slots[i][0] = vdupq_n_u8(static_cast<Byte>(i));
    }
    typename Core::InputNeon input4[Core::kColumns][4];
    typename Core::InputNeon in_g[Core::kColumns][1];
    alignas(16) Byte raw_byte[Core::kColumns][16];
    alignas(16) Byte raw_bit[Core::kColumns][16];

    std::size_t pos = 0;
    // Encode features in 64-row blocks to amortize HybridSearch, then score
    // in 16-row cohorts to minimize sparse continuation-tile waste.
    for (; out.size() - pos >= 64; pos += 64) {
      for (std::size_t j = 0; j < core_.columns_.size(); ++j) {
        const auto& col = core_.columns_[j];
        Core::template encode_neon_groups<4>(
            col, rows.data() + pos * width + col.source, width, 64, input4[j]);
      }
      for (unsigned g = 0; g < 4; ++g) {
        for (std::size_t j = 0; j < core_.columns_.size(); ++j) {
          in_g[j][0] = input4[j][g];
          vst1q_u8(raw_byte[j], in_g[j][0].byte);
          vst1q_u8(raw_bit[j], in_g[j][0].bit);
        }
        score_neon_cohort<Wide>(in_g, raw_byte, raw_bit, slots, 16,
                                out.data() + pos + 16 * g, roots);
      }
    }
    for (; pos < out.size(); pos += 16) {
      const unsigned lanes = std::min<std::size_t>(16, out.size() - pos);
      double tail[16]{};
      double* dst = lanes == 16 ? out.data() + pos : tail;
      for (std::size_t j = 0; j < core_.columns_.size(); ++j) {
        const auto& col = core_.columns_[j];
        Core::template encode_neon_groups<1>(
            col, rows.data() + pos * width + col.source, width, lanes, in_g[j]);
        vst1q_u8(raw_byte[j], in_g[j][0].byte);
        vst1q_u8(raw_bit[j], in_g[j][0].bit);
      }
      score_neon_cohort<Wide>(in_g, raw_byte, raw_bit, slots, lanes, dst,
                              roots);
      if (lanes < 16) {
        std::copy_n(tail, lanes, out.data() + pos);
        break;
      }
    }
  }
#endif
};
}  // namespace pixie::decision_tree::detail
