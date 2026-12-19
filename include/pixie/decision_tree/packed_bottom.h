#pragma once

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <span>
#include <stdexcept>
#include <vector>

#if defined(__AVX2__) || defined(__AVX512BW__)
#include <immintrin.h>
#endif

#include "pixie/decision_tree/bottom_up.h"
#include "pixie/decision_tree/detail/irregular.h"

namespace pixie::decision_tree {

/// Experimental bottom-up scorer for connected tiles of up to 31 splits.
/// Each six-byte instruction selects a byte exit ID across a group of rows.
template <class T>
class PackedBottomForest {
  using Core = BottomUpForest<T>;
  using Byte = std::uint8_t;
  static constexpr unsigned kLeaves = Core::kLeaves;
  struct Tile {
    std::size_t op, first_child;
    unsigned children;
  };
  std::vector<std::size_t> roots_;
  std::vector<Tile> tiles_;
  Core core_;

 public:
  /// Copies mixed splits and double payloads in source leaf ID order. Throws
  /// invalid_argument for malformed trees, mismatched sizes, UINT32_MAX
  /// features or NaN numerical cuts. The BottomUpForest length_error limits
  /// apply to columns, category IDs, cuts and bitmap bytes, but not tree leaf
  /// counts.
  PackedBottomForest(std::span<const std::vector<MixedSplit<T>>> trees,
                     std::span<const std::vector<double>> values)
      : core_(compile(trees, values)) {}

  /// Owned buffer capacity including tile routing, instructions and payloads.
  [[nodiscard]] std::size_t size_bytes() const noexcept {
    return core_.size_bytes() + roots_.capacity() * sizeof(std::size_t) +
           tiles_.capacity() * sizeof(Tile);
  }

  /// Writes raw sums in tree order (zero for an empty forest). Spans must not
  /// overlap and are only borrowed for this call. Throws invalid_argument if
  /// width omits a source, rows.size() != count * width or out.size() != count.
  void evaluate(std::span<const T> rows,
                std::size_t count,
                std::size_t width,
                std::span<double> out) const {
    // With no continuation edges the compiled tiles form one dense program.
    if (tiles_.size() == roots_.size()) {
      core_.evaluate(rows, count, width, out);
      return;
    }
    if (width < core_.width_ || out.size() != count ||
        (count && width > rows.size() / count) ||
        rows.size() != count * width) {
      throw std::invalid_argument("Invalid packed bottom-up batch dimensions");
    }
    std::fill(out.begin(), out.end(), 0.0);
#if defined(__AVX2__) || (defined(__AVX512BW__) && defined(__AVX512VBMI__))
    if (core_.wide_) {
      blocks<true>(rows, width, out);
    } else {
      blocks<false>(rows, width, out);
    }
#else
    for (std::size_t i = 0; i < count; ++i) {
      unsigned ranks[Core::kColumns];
      for (std::size_t j = 0; j < core_.columns_.size(); ++j) {
        const auto& col = core_.columns_[j];
        ranks[j] = col.rank(rows[i * width + col.source]);
      }
      for (auto index : roots_) {
        for (;;) {
          const auto& tile = tiles_[index];
          const auto& tree = core_.trees_[index];
          unsigned id = tree.count ? kLeaves + tree.count - 1 : 0;
          while (id >= kLeaves) {
            const auto& op = core_.ops_[tile.op + id - kLeaves];
            const unsigned r = ranks[op.column];
            const bool left =
                r < 512 && (core_.pool_[op.offset() + r / 8] & (1u << (r % 8)));
            id = left ? op.left : op.right;
          }
          if (id >= tile.children) {
            out[i] += tree.values[id];
            break;
          }
          index = tile.first_child + id;
        }
      }
    }
#endif
  }

 private:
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
      std::vector<Split<T>> splits;
      splits.reserve(tree.size());
      for (const auto& [s, ids] : tree) {
        splits.push_back(s);
        if (!ids.empty()) {
          splits.back().threshold = 0;
        }
      }
      detail::Validate<std::uint32_t, T>(splits, {});
      const auto [choices, count] = detail::partition_tiles<31, T>(splits, {});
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
              std::span<double> out) const {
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
      for (auto root : roots_) {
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
};
}  // namespace pixie::decision_tree
