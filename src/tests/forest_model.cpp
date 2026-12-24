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
