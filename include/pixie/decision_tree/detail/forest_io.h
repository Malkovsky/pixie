#pragma once

#include <pixie/decision_tree.h>
#include <pixie/detail/serialization_frame.h>
#include <pixie/serialization.h>

#include <bit>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace pixie::decision_tree::detail {

inline constexpr auto kForestTag = pixie::detail::artifact_tag("PXFOREST");
inline constexpr auto kUnfusedTag = pixie::detail::artifact_tag("PXUNFUSE");

/// Write one forest in source order, independent of its execution layout.
template <class FloatType>
void WriteForest(BinaryWriter& writer, ForestDescriptor<FloatType> model) {
  const auto trees = model.trees;
  static_assert(std::is_same_v<FloatType, float> ||
                std::is_same_v<FloatType, double>);
  if (!model.output_count ||
      (!model.bias.empty() && model.bias.size() != model.output_count)) {
    throw std::invalid_argument("Invalid forest output dimensions");
  }
  const auto begin = pixie::detail::begin_frame(
      writer, model.fuse_weights ? kForestTag : kUnfusedTag);
  writer.write_u8(sizeof(FloatType));
  writer.write_size(model.feature_count);
  writer.write_size(model.output_count);
  writer.write_u64(std::bit_cast<std::uint64_t>(model.scale));
  // A dense bias bounds the restored output dimension by the payload size.
  for (std::size_t i = 0; i < model.output_count; ++i) {
    writer.write_u64(
        std::bit_cast<std::uint64_t>(model.bias.empty() ? 0.0 : model.bias[i]));
  }

  // Emit backing arrays before their users. Each span consumes the next
  // consecutive elements, so no offsets or pointer values go on the wire.
  const auto categories = writer.write_u64_placeholder();
  std::uint64_t category_count = 0;
  for (const auto& tree : trees) {
    for (const auto& split : tree.splits) {
      for (auto category : split.categories) {
        writer.write_u32(category);
      }
      category_count += split.categories.size();
    }
  }
  writer.patch_u64(categories, category_count);

  const auto splits = writer.write_u64_placeholder();
  std::uint64_t split_count = 0;
  for (const auto& tree : trees) {
    for (const auto& split : tree.splits) {
      writer.write_u32(split.feature);
      writer.write_i32(split.left);
      writer.write_i32(split.right);
      if constexpr (std::is_same_v<FloatType, float>) {
        writer.write_u32(std::bit_cast<std::uint32_t>(split.threshold));
      } else {
        writer.write_u64(std::bit_cast<std::uint64_t>(split.threshold));
      }
      writer.write_u8(static_cast<std::uint8_t>(split.comparison));
      writer.write_u8(static_cast<std::uint8_t>(split.missing));
      writer.write_size(split.categories.size());
    }
    split_count += tree.splits.size();
  }
  writer.patch_u64(splits, split_count);

  const auto leaves = writer.write_u64_placeholder();
  std::uint64_t leaf_count = 0;
  for (const auto& tree : trees) {
    for (double value : tree.leaves) {
      writer.write_u64(std::bit_cast<std::uint64_t>(value));
    }
    leaf_count += tree.leaves.size();
  }
  writer.patch_u64(leaves, leaf_count);

  writer.write_size(trees.size());
  for (const auto& tree : trees) {
    writer.write_size(tree.splits.size());
    writer.write_size(tree.leaves.size());
    writer.write_u32(tree.output);
    writer.write_u32(tree.output_count);
    writer.write_u64(std::bit_cast<std::uint64_t>(tree.weight));
  }
  pixie::detail::end_frame(writer, begin);
}

/// Restore one frame. Forest validates and owns the model before the temporary
/// descriptor storage expires. The caller's cursor advances only on success.
template <class FloatType, class Forest>
Forest ReadForest(BinaryReader& reader,
                  Optimization optimization,
                  bool force_fusion = false) {
  static_assert(std::is_same_v<FloatType, float> ||
                std::is_same_v<FloatType, double>);
  if (optimization > Optimization::Scalar) {
    throw std::invalid_argument("Invalid forest optimization");
  }
  auto candidate = reader;
  auto probe = reader;
  const bool unfused = probe.read_u64() == kUnfusedTag;
  auto input =
      pixie::detail::read_frame(candidate, unfused ? kUnfusedTag : kForestTag);
  if (input.read_u8() != sizeof(FloatType)) {
    throw SerializationError("Wrong forest threshold type",
                             input.byte_offset() - 1);
  }
  const auto count = [&](std::size_t record_bytes) {
    const auto offset = input.byte_offset();
    const auto n = input.read_size();
    if (n > input.remaining() / record_bytes) {
      throw SerializationError("Invalid forest array length", offset);
    }
    return n;
  };
  const auto take = [&]<class T>(std::span<const T>& remaining) {
    const auto offset = input.byte_offset();
    const auto n = input.read_size();
    if (n > remaining.size()) {
      throw SerializationError("Invalid forest span length", offset);
    }
    const auto result = remaining.first(n);
    remaining = remaining.subspan(n);
    return result;
  };

  ForestDescriptor<FloatType> model;
  model.feature_count = input.read_size();
  model.output_count = count(8);
  model.scale = std::bit_cast<double>(input.read_u64());
  if (!model.output_count) {
    throw SerializationError("Forest has no outputs", input.byte_offset());
  }
  std::vector<double> bias(model.output_count);
  for (auto& value : bias) {
    value = std::bit_cast<double>(input.read_u64());
  }
  model.bias = bias;

  std::vector<std::uint32_t> categories(count(4));
  for (auto& category : categories) {
    category = input.read_u32();
  }
  std::span<const std::uint32_t> unused_categories = categories;
  std::vector<Split<FloatType>> splits(count(12 + sizeof(FloatType) + 2 + 8));
  for (auto& split : splits) {
    split.feature = input.read_u32();
    split.left = input.read_i32();
    split.right = input.read_i32();
    if constexpr (std::is_same_v<FloatType, float>) {
      split.threshold = std::bit_cast<float>(input.read_u32());
    } else {
      split.threshold = std::bit_cast<double>(input.read_u64());
    }
    split.comparison = static_cast<Comparison>(input.read_u8());
    split.missing = static_cast<MissingDirection>(input.read_u8());
    if ((split.comparison != Comparison::Less &&
         split.comparison != Comparison::LessEqual &&
         split.comparison != Comparison::In) ||
        (split.missing != MissingDirection::Left &&
         split.missing != MissingDirection::Right)) {
      throw SerializationError("Invalid forest split tag",
                               input.byte_offset() - 2);
    }
    split.categories = take(unused_categories);
  }

  std::vector<double> leaves(count(8));
  for (auto& value : leaves) {
    value = std::bit_cast<double>(input.read_u64());
  }
  std::span<const Split<FloatType>> unused_splits = splits;
  std::span<const double> unused_leaves = leaves;
  std::vector<Tree<FloatType>> trees(count(32));
  for (auto& tree : trees) {
    tree.splits = take(unused_splits);
    tree.leaves = take(unused_leaves);
    tree.output = input.read_u32();
    tree.output_count = input.read_u32();
    tree.weight = std::bit_cast<double>(input.read_u64());
    if (!tree.output_count || tree.output >= model.output_count ||
        tree.output_count > model.output_count - tree.output ||
        tree.leaves.size() % tree.output_count != 0 ||
        tree.leaves.size() / tree.output_count != tree.splits.size() + 1) {
      throw SerializationError("Invalid forest tree dimensions",
                               input.byte_offset() - 32);
    }
  }
  if (!unused_categories.empty() || !unused_splits.empty() ||
      !unused_leaves.empty()) {
    throw SerializationError("Unused forest data", input.byte_offset());
  }
  input.require_zero_padding(7);
  model.trees = trees;
  try {
    model.fuse_weights = !unfused || force_fusion;
    Forest result(model, optimization);
    reader = candidate;
    return result;
  } catch (const std::invalid_argument& error) {
    // Model-wide validation has no single field offset. Report the frame start.
    throw SerializationError(error.what(), reader.byte_offset());
  }
}

}  // namespace pixie::decision_tree::detail
