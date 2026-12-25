#include <gtest/gtest.h>

#include <array>
#include <limits>
#include <vector>

#include "pixie/decision_tree/model.h"

namespace pixie::decision_tree {
namespace {

std::vector<std::byte> Save(const Model& model,
                            ArchiveFormat format,
                            bool metadata) {
  VectorOutputSink sink;
  BinaryWriter writer(sink);
  model.serialize(writer, format, metadata);
  writer.finish();
  return sink.take();
}

template <class T>
void CheckArchive(bool symmetric) {
  const ModelMetadata metadata{"test", "regression", {"x", "unused"}, "{}"};
  const double values[] = {2, 5}, bias[] = {7};
  const Split<T> split[] = {{0, leaf(0), leaf(1), T(0)}};
  const Tree<T> trees[] = {{split, values, 0, 1, 0}, {split, values, 0, 1, -2}};
  const ObliviousLevel<T> levels[] = {{0, 0}};
  const ObliviousTree<T> shared[] = {{levels, values, 0}, {levels, values, -2}};
  const T x[] = {0, 1, 1, 2};
  for (bool fused : {false, true}) {
    auto forest = symmetric ? Model(ObliviousForest<T>(shared, bias, 3, fused),
                                    metadata, 2)
                            : Model(DecisionForest<T>({.trees = trees,
                                                       .bias = bias,
                                                       .scale = 3,
                                                       .fuse_weights = fused}),
                                    metadata, 2);
    for (auto format : {ArchiveFormat::Logical, ArchiveFormat::Throughput,
                        ArchiveFormat::Balanced}) {
      for (bool keep : {false, true}) {
        auto bytes = Save(forest, format, keep);
        for (auto policy : {Optimization::Throughput, Optimization::Balanced}) {
          BinaryReader reader(bytes);
          if (fused) {
            EXPECT_THROW(Model::deserialize(reader, policy, false),
                         std::invalid_argument);
            EXPECT_EQ(reader.position(), 0u);
          }
          auto restored = Model::deserialize(reader, policy);
          EXPECT_TRUE(reader.empty());
          EXPECT_EQ(restored.is_oblivious(), symmetric);
          EXPECT_EQ(restored.metadata().feature_names.size(), keep ? 2u : 0u);
          EXPECT_EQ(restored.metadata().extra, keep ? "{}" : "");
          ASSERT_EQ(restored.tree_output_offsets().size(), 3u);
          EXPECT_EQ(restored.tree_output_offsets().back(), 2u);
          EXPECT_EQ(restored.fuse_weights(), fused);
          EXPECT_EQ(restored.feature_count(), 2u);
          std::array<double, 2> out;
          restored.template predict<T>(x, 2, 2, out);
          EXPECT_EQ(out, (std::array<double, 2>{-5, -23}));
          restored.template predict_per_tree<T>(x, 2, 2, out, 1);
          EXPECT_EQ(out,
                    (std::array<double, 2>{fused ? 0. : 2., fused ? 0. : 5.}));
          BinaryReader again(bytes);
          auto converted = Model::deserialize(again, policy, true);
          EXPECT_TRUE(converted.fuse_weights());
          converted.template predict<T>(x, 2, 2, out, Accumulation::Accurate);
          EXPECT_EQ(out, (std::array<double, 2>{-5, -23}));
        }
        bytes.pop_back();
        BinaryReader truncated(bytes);
        EXPECT_THROW(Model::deserialize(truncated), std::invalid_argument);
        EXPECT_EQ(truncated.position(), 0u);
      }
    }
  }
}

TEST(ForestModel, PortableRoundTrips) {
  for (bool symmetric : {false, true}) {
    CheckArchive<float>(symmetric);
    CheckArchive<double>(symmetric);
  }
}

TEST(ForestModel, LegacyFrame) {
  VectorOutputSink sink;
  BinaryWriter writer(sink);
  DecisionForest<float>(ForestDescriptor<float>{}).serialize(writer);
  writer.finish();
  BinaryReader reader(sink.bytes());
  auto model = Model::deserialize(reader);
  EXPECT_TRUE(reader.empty());
  EXPECT_TRUE(model.fuse_weights());
  EXPECT_TRUE(model.is_float32());
  EXPECT_EQ(model.tree_count(), 0u);
}

TEST(ForestModel, CategoricalPreorderAndLargeIndex) {
  const uint32_t ids[] = {7, 42};
  const Split<float> fork[] = {
      {0, node(2), node(1), 0, Comparison::In, MissingDirection::Left, ids},
      {1, leaf(3), leaf(2), 0},
      {1, leaf(1), leaf(0), 0}};
  const double values[] = {1, 2, 3, 4};
  std::vector<Split<float>> chain;
  for (int i = 0; i < 32; ++i) {
    chain.push_back({1, leaf(i), i == 31 ? leaf(32) : node(i + 1), float(i)});
  }
  std::array<double, 33> payload{};
  payload.back() = 10;
  const Tree<float> trees[] = {{fork, values, 0, 1, 2},
                               {chain, payload},
                               {{}, std::span(values).first(1)}};
  const double bias[] = {3};
  const float rows[] = {7, 0, 42, 32, 1, 0, 1, 32};
  for (auto policy : {Optimization::Scalar, Optimization::Balanced}) {
    Model model(DecisionForest<float>(
        {.trees = trees, .bias = bias, .scale = 2, .fuse_weights = false},
        policy));
    for (auto format : {ArchiveFormat::Balanced, ArchiveFormat::Throughput}) {
      const auto bytes = Save(model, format, false);
      BinaryReader reader(bytes);
      const auto loaded = Model::deserialize(reader, policy);
      EXPECT_EQ(loaded.scale(), 2);
      EXPECT_EQ(loaded.bias()[0], 3);
      EXPECT_EQ(loaded.weights()[0], 2);
      EXPECT_EQ(loaded.tree_outputs()[1], 0u);
      std::array<double, 4> out;
      loaded.predict<float>(rows, 4, 2, out);
      EXPECT_EQ(out, (std::array<double, 4>{13, 29, 21, 37}));
      EXPECT_THROW(loaded.predict<float>(rows, 4, 1, out),
                   std::invalid_argument);
      EXPECT_THROW(loaded.predict<double>({}, 0, 2, {}), std::invalid_argument);
    }
  }
}

TEST(ForestModel, RejectInvalidOptionsAndDimensions) {
  using F = DecisionForest<float>;
  const ForestDescriptor<float> desc{.feature_count = 2};
  EXPECT_THROW(Model(F(desc), {}, 1), std::invalid_argument);
  EXPECT_THROW(Model(F(desc), {{}, {}, {"only"}, {}}, 2),
               std::invalid_argument);
  const Model model{F(desc)};
  EXPECT_THROW(Save(model, static_cast<ArchiveFormat>(255), false),
               std::invalid_argument);
  BinaryReader reader({});
  EXPECT_THROW(Model::deserialize(reader, static_cast<Optimization>(255)),
               std::invalid_argument);
  EXPECT_THROW(detail::ReadOptimized<float>(reader, Optimization::Balanced,
                                            true, true, false),
               std::invalid_argument);
}

TEST(ForestModel, InvalidOptimizedDescriptors) {
  Split<float> splits[] = {{0, leaf(0), leaf(1), 0}, {0, leaf(2), leaf(1), 0}};
  const double values[] = {0, 1, 2};
  Tree<float> trees[] = {
      {std::span(splits).first(1), std::span(values).first(2)}};
  ForestDescriptor<float> desc{.trees = trees};
  auto write = [&] {
    VectorOutputSink sink;
    BinaryWriter writer(sink);
    detail::WriteOptimized(writer, desc, true);
    writer.finish();
    return sink.take();
  };
  EXPECT_FALSE(write().empty());
  auto reject = [&] { EXPECT_THROW(write(), std::invalid_argument); };
  desc.output_count = 0;
  reject();
  desc.output_count = 1;
  desc.bias = values;
  reject();
  desc.bias = {};
  trees[0].output = 1;
  reject();
  trees[0].output = 0;
  for (unsigned width : {0, 2}) {
    trees[0].output_count = width;
    reject();
  }
  trees[0].output_count = 1;
  for (auto child : {leaf(0), leaf(2), node(0), node(1)}) {
    splits[0].right = child;
    reject();
  }
  splits[0].right = leaf(1);
  splits[0].threshold = std::numeric_limits<float>::quiet_NaN();
  reject();
  splits[0].threshold = 0;
  splits[0].missing = static_cast<MissingDirection>(255);
  reject();
  splits[0].missing = MissingDirection::Right;
  splits[0].comparison = static_cast<Comparison>(255);
  reject();
  splits[0].comparison = Comparison::Less;
  const uint32_t ids[] = {1};
  splits[0].categories = ids;
  reject();
  splits[0].categories = {};
  desc.feature_count = 1;
  splits[0].feature = 1;
  reject();
  splits[0].feature = 0;
  trees[0].leaves = values;
  reject();
  trees[0].splits = splits;
  reject();
}

TEST(ForestModel, CorruptGeneralFrameDoesNotConsumeInput) {
  const uint32_t ids[] = {1, 5};
  const Split<float> split[] = {
      {0, leaf(0), leaf(1), 0, Comparison::In, MissingDirection::Left, ids}};
  const double values[] = {1, 2};
  const Tree<float> trees[] = {{split, values}};
  const Model model{DecisionForest<float>({.trees = trees})};
  auto bytes = Save(model, ArchiveFormat::Balanced, false);
  auto reject = [&](size_t offset, unsigned value) {
    SCOPED_TRACE(offset);
    auto corrupt = bytes;
    corrupt.at(offset) = std::byte(value);
    BinaryReader reader(corrupt);
    EXPECT_THROW(Model::deserialize(reader), SerializationError);
    EXPECT_EQ(reader.position(), 0u);
  };
  // V1 header and flags, output directory, tree entry, split and category list.
  constexpr size_t body = 37, tree = body + 40, op = tree + 12,
                   ids_count = op + 9;
  reject(28, 0);
  reject(body + 8, 0);
  reject(body + 8, 255);
  reject(tree, 255);
  reject(tree + 4, 1);
  reject(tree + 8, 0);
  reject(tree + 8, 2);
  reject(op, 1);
  reject(op + 4, 3);
  reject(op + 4, 8);
  reject(op + 5, 1);
  reject(ids_count, 255);
  reject(ids_count, 5);
  reject(ids_count + 16 + 16, 0);  // Left-leaf mask.
  bytes = Save(model, ArchiveFormat::Logical, false);
  reject(27, 0);
  bytes = Save(model, ArchiveFormat::Logical, true);
  reject(body + 24, 2);

  const Split<float> numeric[] = {{0, leaf(0), leaf(1), 0}};
  const Tree<float> stump[] = {{numeric, values}};
  bytes = Save(Model(DecisionForest<float>({.trees = stump})),
               ArchiveFormat::Throughput, false);
  // IEEE-754 quiet NaN in the threshold field fails model-wide validation.
  bytes[op + 11] = std::byte{0xc0};
  reject(op + 12, 0x7f);
}

TEST(ForestModel, TruncatedSymmetricLeafVector) {
  const ObliviousLevel<float> levels[] = {{0, 0}};
  const double values[] = {1, 2};
  const ObliviousTree<float> trees[] = {{levels, values}};
  auto bytes =
      Save(Model(ObliviousForest<float>(trees)), ArchiveFormat::Logical, false);
  // Increasing the depth leaves enough bytes for both levels but not four
  // leaves.
  bytes.at(69) = std::byte{2};
  BinaryReader reader(bytes);
  EXPECT_THROW(Model::deserialize(reader), SerializationError);
  EXPECT_EQ(reader.position(), 0u);
}

TEST(ForestModel, FixedSymmetricV1) {
  // Frozen little-endian frame: one constant double tree, weight -2,
  // payload 4, scale 3 and bias 7. No metadata, no input columns.
  std::array<unsigned char, 96> bytes{
      'P', 'X', 'D', 'T', 'M', 'O', 'D', 'L', 1, 0, 0, 0,  0,  0, 0, 0,
      96,  0,   0,   0,   0,   0,   0,   0,   0, 8, 1, 0,  0,  0, 0, 0,
      0,   0,   0,   0,   0,   1,   0,   0,   0, 0, 0, 0,  0,  0, 0, 0,
      0,   0,   0,   8,   64,  0,   0,   0,   0, 0, 0, 28, 64, 1, 0, 0,
      0,   0,   0,   0,   0,   0,   0,   0,   0, 0, 0, 0,  0,  0, 0, 0,
      0,   0,   0,   0,   192, 0,   0,   0,   0, 0, 0, 16, 64};
  BinaryReader reader(std::as_bytes(std::span(bytes)));
  auto model = Model::deserialize(reader);
  double out[1];
  model.predict<double>({}, 1, 0, out);
  EXPECT_EQ(out[0], -17);
  model.predict_per_tree<double>({}, 1, 0, out);
  EXPECT_EQ(out[0], 4);
  for (size_t pos : {8, 24, 25, 26, 27, 36, 37, 61, 69, 95}) {
    bytes[pos] ^= 255;
    BinaryReader invalid(std::as_bytes(std::span(bytes)));
    EXPECT_THROW(Model::deserialize(invalid), std::invalid_argument);
    EXPECT_EQ(invalid.position(), 0u);
    bytes[pos] ^= 255;
  }
}
}  // namespace
}  // namespace pixie::decision_tree
