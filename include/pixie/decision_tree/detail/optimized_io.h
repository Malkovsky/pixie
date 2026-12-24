#pragma once

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "pixie/decision_tree.h"
#include "pixie/serialization.h"

namespace pixie::decision_tree {

template <class T>
class DecisionForest;

namespace detail {

// A false predicate eliminates its entire left subtree. The first surviving
// DFS leaf is the answer. Balanced stores one mask per instruction for up to
// 32 leaves, otherwise a half-open leaf interval. Never store SIMD tables.
struct LeftLeaves {
  std::uint32_t first, end;
};

template <class Emit>
void OptimizedIndex(std::span<const LeftLeaves> ranges, Emit emit) {
  for (auto [first, end] : ranges) {
    if (ranges.size() < 32) {
      // At least one leaf lies to the right, so end is at most 31.
      emit((std::uint32_t{1} << end) - (std::uint32_t{1} << first));
    } else {
      emit(first);
      emit(end);
    }
  }
}

// The enclosing frame supplies precision, fusion state and archive variant.
// Each source-order tree has a directory entry, preorder instructions, DFS
// leaf vectors and (Balanced only) its index. A left subtree of L splits
// occupies the next L instructions and L+1 leaf vectors.
template <class T>
void WriteOptimized(BinaryWriter& writer,
                    ForestDescriptor<T> model,
                    bool balanced) {
  static_assert(std::is_same_v<T, float> || std::is_same_v<T, double>);
  if (!model.output_count ||
      (!model.bias.empty() && model.bias.size() != model.output_count)) {
    throw std::invalid_argument("Invalid optimized forest dimensions");
  }
  auto features = model.feature_count;
  if (!features) {
    for (const auto& tree : model.trees) {
      for (const auto& split : tree.splits) {
        features = std::max(features, std::size_t{split.feature} + 1);
      }
    }
  }
  const auto real = [&](double x) {
    writer.write_u64(std::bit_cast<std::uint64_t>(x));
  };
  writer.write_size(features);
  writer.write_size(model.output_count);
  real(model.scale);
  for (std::size_t i = 0; i < model.output_count; ++i) {
    real(model.bias.empty() ? 0. : model.bias[i]);
  }
  writer.write_size(model.trees.size());
  for (const auto& tree : model.trees) {
    const auto n = tree.splits.size();
    const auto width = tree.output_count;
    if (n > INT32_MAX || !width || tree.output >= model.output_count ||
        width > model.output_count - tree.output ||
        tree.leaves.size() % width || tree.leaves.size() / width != n + 1) {
      throw std::invalid_argument("Invalid optimized tree dimensions");
    }
    writer.write_u32(static_cast<std::uint32_t>(n));
    writer.write_u32(tree.output);
    writer.write_u32(width);
    if (!model.fuse_weights) {
      real(tree.weight);
    }

    // Source node and leaf IDs need not be in traversal order. Record each
    // subtree's first leaf on entry and its extent in reverse preorder.
    std::vector<std::int32_t> pending{n ? node(0) : leaf(0)}, order, leaves;
    std::vector<std::uint32_t> sizes(n);
    std::vector<bool> seen(n + 1);
    std::vector<LeftLeaves> ranges;
    while (!pending.empty()) {
      const auto id = pending.back();
      pending.pop_back();
      if (id < 0) {
        if (static_cast<std::size_t>(~id) > n || seen[~id]) {
          throw std::invalid_argument("Invalid optimized leaf");
        }
        seen[~id] = true;
        leaves.push_back(~id);
        continue;
      }
      if (static_cast<std::size_t>(id) >= n || sizes[id]) {
        throw std::invalid_argument("Invalid optimized split");
      }
      sizes[id] = 1;
      order.push_back(id);
      ranges.push_back({static_cast<std::uint32_t>(leaves.size()), 0});
      pending.push_back(tree.splits[id].right);
      pending.push_back(tree.splits[id].left);
    }
    if (order.size() != n) {
      throw std::invalid_argument("Unreachable optimized split");
    }
    const auto size = [&](std::int32_t id) { return id < 0 ? 0u : sizes[id]; };
    for (auto i = n; i-- > 0;) {
      const auto& s = tree.splits[order[i]];
      sizes[order[i]] += size(s.left) + size(s.right);
      ranges[i].end = ranges[i].first + size(s.left) + 1;
    }
    for (auto id : order) {
      const auto& s = tree.splits[id];
      if (s.feature >= features || s.feature == UINT32_MAX ||
          s.comparison > Comparison::In ||
          s.missing > MissingDirection::Right ||
          (s.comparison != Comparison::In &&
           (!s.categories.empty() || std::isnan(s.threshold)))) {
        throw std::invalid_argument("Invalid optimized predicate");
      }
      writer.write_u32(s.feature);
      writer.write_u8(static_cast<std::uint8_t>(s.comparison) |
                      (static_cast<std::uint8_t>(s.missing) << 2));
      writer.write_u32(size(s.left));
      if (s.comparison == Comparison::In) {
        writer.write_size(s.categories.size());
        for (auto category : s.categories) {
          writer.write_u32(category);
        }
      } else if constexpr (std::is_same_v<T, float>) {
        writer.write_u32(std::bit_cast<std::uint32_t>(s.threshold));
      } else {
        real(s.threshold);
      }
    }
    for (auto id : leaves) {
      for (double value : tree.leaves.subspan(std::size_t(id) * width, width)) {
        real(model.fuse_weights ? value * tree.weight : value);
      }
    }
    if (balanced) {
      OptimizedIndex(ranges,
                     [&](std::uint32_t word) { writer.write_u32(word); });
    }
  }
}

template <class T>
DecisionForest<T> ReadOptimized(BinaryReader& reader,
                                Optimization policy,
                                bool balanced,
                                bool stored_fused,
                                bool load_fused) {
  static_assert(std::is_same_v<T, float> || std::is_same_v<T, double>);
  if (policy > Optimization::Scalar || (stored_fused && !load_fused)) {
    throw std::invalid_argument("Invalid optimized forest load options");
  }
  auto input = reader;
  const auto count = [&](std::size_t bytes) {
    const auto n = input.read_u64();
    if (n > input.remaining() / bytes) {
      throw SerializationError("Invalid optimized array length",
                               input.byte_offset() - 8);
    }
    return static_cast<std::size_t>(n);
  };
  const auto real = [&] { return std::bit_cast<double>(input.read_u64()); };
  ForestDescriptor<T> model;
  model.fuse_weights = load_fused;
  model.feature_count = input.read_size();
  model.output_count = count(8);
  if (!model.output_count) {
    throw SerializationError("Missing optimized outputs",
                             input.byte_offset() - 8);
  }
  model.scale = real();
  std::vector<double> bias(model.output_count);
  std::generate(bias.begin(), bias.end(), real);
  model.bias = bias;
  std::vector<Tree<T>> trees(count(stored_fused ? 20 : 28));
  std::vector<std::vector<Split<T>>> code(trees.size());
  std::vector<std::vector<double>> values(trees.size());
  std::vector<std::vector<std::uint32_t>> sets;
  for (std::size_t t = 0; t < trees.size(); ++t) {
    auto& tree = trees[t];
    const auto offset = input.byte_offset();
    const auto n = input.read_u32();
    tree.output = input.read_u32();
    const auto width = tree.output_count = input.read_u32();
    if (!stored_fused) {
      tree.weight = real();
    }
    const auto op_bytes = 9 + sizeof(T) + (balanced ? (n < 32 ? 4 : 8) : 0);
    if (n > INT32_MAX || !width || tree.output >= model.output_count ||
        width > model.output_count - tree.output ||
        n > input.remaining() / op_bytes ||
        n + 1 > (input.remaining() - n * op_bytes) / 8 / width) {
      throw SerializationError("Invalid optimized tree dimensions", offset);
    }

    // Partition each subtree's instruction and leaf intervals in preorder.
    // Only nonempty instruction intervals go on the stack. Each iteration
    // consumes exactly one split, so cycles and shared children are impossible.
    struct Subtree {
      std::uint32_t first, splits;
    };
    std::vector<Subtree> pending{{0, n}};
    std::vector<LeftLeaves> ranges;
    code[t].resize(n);
    for (std::uint32_t i = 0; i < n; ++i) {
      const auto [first, splits] = pending.back();
      pending.pop_back();
      auto& s = code[t][i];
      s.feature = input.read_u32();
      const auto flags = input.read_u8();
      s.comparison = static_cast<Comparison>(flags & 3);
      s.missing = static_cast<MissingDirection>(flags >> 2);
      const auto left = input.read_u32();
      if (left >= splits || s.feature >= model.feature_count ||
          s.feature == UINT32_MAX || s.comparison > Comparison::In ||
          s.missing > MissingDirection::Right) {
        throw SerializationError("Invalid optimized instruction",
                                 input.byte_offset() - 9);
      }
      const auto right = splits - left - 1;
      const auto middle = first + left + 1;
      s.left = left ? node(i + 1) : leaf(first);
      s.right = right ? node(i + 1 + left) : leaf(middle);
      if (right) {
        pending.push_back({middle, right});
      }
      if (left) {
        pending.push_back({first, left});
      }
      if (balanced) {
        ranges.push_back({first, middle});
      }
      if (s.comparison == Comparison::In) {
        auto& ids = sets.emplace_back(count(4));
        for (auto& id : ids) {
          id = input.read_u32();
        }
        s.categories = ids;
      } else if constexpr (std::is_same_v<T, float>) {
        s.threshold = std::bit_cast<float>(input.read_u32());
      } else {
        s.threshold = real();
      }
    }
    const auto length = (std::size_t{n} + 1) * width;
    if (length > input.remaining() / 8) {
      throw SerializationError("Truncated optimized leaves",
                               input.byte_offset());
    }
    values[t].resize(length);
    std::generate(values[t].begin(), values[t].end(), real);
    tree.splits = code[t];
    tree.leaves = values[t];
    OptimizedIndex(ranges, [&](std::uint32_t expected) {
      if (input.read_u32() != expected) {
        throw SerializationError("Inconsistent optimized index",
                                 input.byte_offset() - 4);
      }
    });
  }
  model.trees = trees;
  try {
    DecisionForest<T> result(model, policy);
    reader = input;
    return result;
  } catch (const std::invalid_argument& error) {
    throw SerializationError(error.what(), reader.byte_offset());
  }
}

}  // namespace detail
}  // namespace pixie::decision_tree
