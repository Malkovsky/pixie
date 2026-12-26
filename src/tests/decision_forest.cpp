#include <gtest/gtest.h>
#include <pixie/decision_tree/forest.h>
#include <pixie/decision_tree/oblivious.h>
#include <pixie/serialization.h>

#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <ranges>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace pixie::decision_tree {
namespace {

template <class T>
class DecisionForestTest : public testing::Test {
 protected:
  using Forest = DecisionForest<T>;
  static_assert(std::derived_from<Forest, DecisionForestBase<Forest, T>>);
  static_assert(std::derived_from<Forest, SerializationBase<Forest>>);
};

using FeatureTypes = testing::Types<float, double>;
TYPED_TEST_SUITE(DecisionForestTest, FeatureTypes);

TEST(ObliviousPrediction, PaddedLevelsAndRowBoundaries) {
  for (unsigned depth : {1, 5, 6, 7, 8, 9}) {
    for (unsigned width : {1, 8, 9, 16, 17, 32, 33}) {
      std::vector<ObliviousLevel<float>> levels;
      for (unsigned i = 0; i < depth; ++i) {
        levels.push_back({width - 1 - i % width, float(i)});
      }
      std::vector<double> leaves(1u << depth);
      for (unsigned i = 0; i < leaves.size(); ++i) {
        leaves[i] = i;
      }
      // The final tree is unpaired on the two-tree SIMD path.
      const ObliviousTree<float> trees[] = {
          {levels, leaves, -3},
          {{}, std::span(leaves).subspan(1, 1)},
          {levels, leaves, 1}};
      const ObliviousForest<float> forest(trees, 3, 0.5);
      std::vector<float> input(79 * width);
      const float probes[] = {INFINITY, NAN, -INFINITY, 0, 1, 3, 6, 9};
      for (unsigned i = 0; i < input.size(); ++i) {
        input[i] = probes[(i + i / width) % 8];
      }
      std::vector<double> out(79);
      const ObliviousForest<float> unscaled(trees);
      std::vector<double> raw(79);
      unscaled.predict(input, 79, width, raw);
      forest.predict(input, 79, width, out);
      for (unsigned r = 0; r < 79; ++r) {
        unsigned id = 0;
        for (unsigned j = 0; j < depth; ++j) {
          if (input[r * width + levels[j].feature] > float(j)) {
            id |= 1u << j;
          }
        }
        ASSERT_EQ(out[r], 3.5 - id);
        ASSERT_EQ(raw[r], 1.0 - 2.0 * id);
        ASSERT_EQ(forest.predict(std::span(input).subspan(r * width, width)),
                  out[r]);
      }
    }
  }
}

TYPED_TEST(DecisionForestTest, ObliviousLevelOrderAndTails) {
  using T = TypeParam;
  ObliviousLevel<T> levels[] = {
      {0, 0}, {1, 0, Comparison::Less, MissingDirection::Right}};
  double leaves[] = {1, 2, 3, 4};
  const double constant[] = {5};
  const ObliviousTree<T> trees[] = {{levels, leaves, 2}, {{}, constant}};
  const ObliviousForest<T> forest(trees, 1, -2);
  levels[0].threshold = 10;
  leaves[0] = 100;
  EXPECT_EQ(forest.tree_count(), 2u);
  EXPECT_EQ(forest.leaf_count(), 5u);
  EXPECT_EQ(forest.feature_count(), 2u);
  EXPECT_GT(forest.size_bytes(), 0u);
  std::vector<T> rows;
  std::vector<double> expected, parts;
  for (int i = 0; i < 129; ++i) {
    rows.push_back(i & 1 ? 1 : (i & 4 ? NAN : 0));
    rows.push_back(i & 2 ? (i & 4 ? NAN : 0) : -1);
    rows.push_back(42);
    double value = 2 * (1 + i % 4);
    parts.insert(parts.end(), {value, 5});
    expected.push_back(1 - 2 * (value + 5));
  }
  std::vector<double> out(129);
  for (auto mode : {Accumulation::Fast, Accumulation::Accurate}) {
    forest.predict(rows, 129, 3, out, mode);
    EXPECT_EQ(out, expected);
    EXPECT_EQ(forest.predict(std::span(rows).first(3), mode), expected[0]);
  }
  out.resize(parts.size());
  forest.predict_per_tree(rows, 129, 3, out);
  EXPECT_EQ(out, parts);
  EXPECT_THROW((void)forest.predict({}), std::invalid_argument);
  levels[0].comparison = Comparison::In;
  EXPECT_THROW((ObliviousForest<T>{trees}), std::invalid_argument);
  levels[0] = {UINT32_MAX, 0};
  EXPECT_THROW((ObliviousForest<T>{trees}), std::invalid_argument);
  levels[0] = {0, NAN};
  EXPECT_THROW((ObliviousForest<T>{trees}), std::invalid_argument);
  levels[0] = {0, 0, Comparison::Less, static_cast<MissingDirection>(255)};
  EXPECT_THROW((ObliviousForest<T>{trees}), std::invalid_argument);
  levels[0] = {0, 0};
  const std::array<ObliviousLevel<T>, std::numeric_limits<size_t>::digits>
      deep{};
  const ObliviousTree<T> overflow[] = {{deep, constant}};
  EXPECT_THROW((ObliviousForest<T>{overflow}), std::invalid_argument);
  const ObliviousTree<T> bad[] = {{levels, constant}};
  EXPECT_THROW((ObliviousForest<T>{bad}), std::invalid_argument);
}

TYPED_TEST(DecisionForestTest, ObliviousBinningLimitsPreserveScale) {
  using T = TypeParam;
  for (auto [depth, width] :
       {std::pair{0u, 0u}, {8u, 32u}, {8u, 128u}, {8u, 129u}, {9u, 1u}}) {
    std::vector<ObliviousLevel<T>> levels(depth);
    for (auto& level : levels) {
      level = {width - 1, 0};
    }
    std::vector<double> leaves(1u << depth, 1);
    leaves.back() = 2;
    std::vector<ObliviousTree<T>> trees(257, {levels, leaves});
    const ObliviousForest<T> forest(trees, 0, 0.5);
    std::vector<T> input(81 * width, 1);
    std::array<double, 81> out;
    forest.predict(input, out.size(), width, out);
    for (double score : out) {
      EXPECT_EQ(score, 257);
    }
  }
}

TYPED_TEST(DecisionForestTest, ObliviousBatchMatchesSourceLevels) {
  using T = TypeParam;
  const T next = std::nextafter(T{1}, T{2});
  const T probes[] = {NAN,     -INFINITY, 1, next, std::nextafter(next, T{2}),
                      INFINITY};
  auto check = [&](unsigned depth, unsigned cuts, unsigned count) {
    SCOPED_TRACE(testing::Message() << depth << " depth, " << cuts << " cuts, "
                                    << count << " rows");
    std::vector<std::array<ObliviousLevel<T>, 8>> levels(256);
    std::vector<std::array<double, 256>> leaves(256);
    std::vector<ObliviousTree<T>> trees;
    for (unsigned t = 0; t < 256; ++t) {
      const unsigned d = depth ? depth : t % 9;
      levels[t][0] = {0, T(t % cuts)};
      for (unsigned i = 1; i < d; ++i) {
        levels[t][i] = {
            1 + i % 3, t & 1 ? next : T{1},
            i & 1 ? Comparison::Less : Comparison::LessEqual,
            (t + i) & 2 ? MissingDirection::Right : MissingDirection::Left};
      }
      for (unsigned i = 0; i < (1u << d); ++i) {
        leaves[t][i] = 256 * t + i + 0x1p-25;
      }
      trees.push_back({std::span(levels[t]).first(d),
                       std::span(leaves[t]).first(1u << d),
                       t % 3 ? 0.5 : -2.0});
    }
    const ObliviousForest<T> forest(trees, 3, -0.25);
    EXPECT_GE(forest.size_bytes(), forest.leaf_count() * sizeof(double));
    std::vector<T> rows;
    std::vector<double> expected, parts;
    for (unsigned r = 0; r < count; ++r) {
      rows.insert(rows.end(), {r ? T(r - 1) : T(NAN), probes[r % 6],
                               probes[(r / 6) % 6], probes[(r / 36) % 6], 42});
      const auto row = std::span(rows).last(5);
      double sum = 0;
      for (const auto& tree : trees) {
        unsigned id = 0;
        for (const auto& level : tree.levels | std::views::reverse) {
          const T x = row[level.feature];
          const bool right =
              std::isnan(x) ? level.missing == MissingDirection::Right
              : level.comparison == Comparison::Less ? x >= level.threshold
                                                     : x > level.threshold;
          id = 2 * id + right;
        }
        parts.push_back(tree.weight * tree.leaves[id]);
        sum += parts.back();
      }
      expected.push_back(3 - 0.25 * sum);
      ASSERT_EQ(forest.predict(row), expected.back()) << r;
    }
    std::vector<double> out(parts.size());
    forest.predict_per_tree(rows, count, 5, out);
    EXPECT_EQ(out, parts);
    for (auto mode : {Accumulation::Fast, Accumulation::Accurate}) {
      out.assign(count, NAN);
      forest.predict(rows, count, 5, out, mode);
      EXPECT_EQ(out, expected);
    }
  };
  for (unsigned depth = 1; depth <= 8; ++depth) {
    check(depth, 16, 64);
  }
  check(5, 16, 85);
  check(6, 16, 100);
  check(8, 16, 115);
  check(0, 16, 143);  // Mixed depths 0 through 8.
  check(8, 254, 257);
  check(8, 255, 257);
}

TYPED_TEST(DecisionForestTest, WidthThresholdsMatchScalar) {
  using T = TypeParam;
  for (unsigned width : {6u, 10u, 16u, 34u}) {
    SCOPED_TRACE(width);
    std::vector<Split<T>> splits(width);
    std::vector<Tree<T>> trees;
    const double leaves[] = {1.25, -0.75};
    for (unsigned f = 0; f < width; ++f) {
      splits[f] = {f,
                   leaf(0),
                   leaf(1),
                   T(f),
                   f & 1 ? Comparison::Less : Comparison::LessEqual,
                   f & 2 ? MissingDirection::Right : MissingDirection::Left};
      trees.push_back({std::span(splits).subspan(f, 1), leaves});
    }
    const ForestDescriptor<T> desc{.trees = trees, .feature_count = width};
    const DecisionForest<T> fast(desc, Optimization::Balanced);
    const DecisionForest<T> scalar(desc, Optimization::Scalar);
    std::vector<T> rows(71 * width);
    for (std::size_t i = 0; i < rows.size(); ++i) {
      rows[i] = i % 19 == 0 ? std::numeric_limits<T>::quiet_NaN()
                            : T(int(i % (width + 3)) - 1);
    }
    for (std::size_t n : {8u, 24u, 71u}) {
      std::vector<double> out(n, NAN), expected(n, NAN);
      fast.predict(std::span(rows).first(n * width), n, width, out);
      scalar.predict(std::span(rows).first(n * width), n, width, expected);
      EXPECT_EQ(out, expected);
    }
  }
}

TYPED_TEST(DecisionForestTest, HybridSearchMatchesScalarAtCutBoundaries) {
  using T = TypeParam;
  const double leaves[][2] = {{0, 1}, {0, 2}};  // Distinguish tied cuts.
  const T inf = std::numeric_limits<T>::infinity();
  for (unsigned cuts : {7, 8, 9, 15, 16, 17, 31, 32, 33, 63, 64, 65, 127, 128,
                        129, 253, 254, 255}) {
    SCOPED_TRACE(cuts);
    std::array<Split<T>, 256> splits;
    std::array<ObliviousLevel<T>, 256> levels;
    std::vector<Tree<T>> trees;
    std::vector<ObliviousTree<T>> oblivious;
    std::vector<T> rows{NAN, -NAN, -inf, inf, -T{0}, T{0}};
    for (unsigned i = 0; i < splits.size(); ++i) {
      const unsigned j = i % cuts;
      const T x = j < 2                     ? -inf
                  : j / 2 == (cuts - 1) / 2 ? inf
                                            : T(j / 2) - T(cuts / 4);
      const auto cmp = j % 2 ? Comparison::Less : Comparison::LessEqual;
      // Oblivious bins group cuts by missing direction. Keep all distinct
      // cuts together so 255 forces fallback, then repeat with NaNs left.
      const auto missing =
          i < cuts ? MissingDirection::Right : MissingDirection::Left;
      splits[i] = {0, leaf(0), leaf(1), x, cmp, missing};
      levels[i] = {0, x, cmp, missing};
      trees.push_back({std::span(splits).subspan(i, 1), leaves[j % 2]});
      oblivious.push_back({std::span(levels).subspan(i, 1), leaves[j % 2]});
      if (i < cuts && j % 2 == 0) {
        rows.insert(rows.end(),
                    {std::nextafter(x, -inf), x, std::nextafter(x, inf)});
      }
    }
    rows.resize((rows.size() + 255) / 256 * 256 + 1, -T{0});
    const ForestDescriptor<T> model{.trees = trees};
    std::vector<double> expected(rows.size()), out(rows.size());
    DecisionForest<T>(model, Optimization::Scalar)
        .predict(rows, rows.size(), 1, expected, Accumulation::Fast);
    DecisionForest<T>(model, Optimization::Throughput)
        .predict(rows, rows.size(), 1, out, Accumulation::Fast);
    EXPECT_EQ(out, expected);
    out.assign(rows.size(), NAN);
    ObliviousForest<T>(oblivious).predict(rows, rows.size(), 1, out,
                                          Accumulation::Fast);
    EXPECT_EQ(out, expected);
  }
}

TYPED_TEST(DecisionForestTest, InterleavedNumericalTilesAndTail) {
  using T = TypeParam;
  using Forest = DecisionForest<T>;
  for (int count : {32, 513}) {
    std::vector<Split<T>> splits;
    std::vector<double> values;
    for (int i = 0; i < count; ++i) {
      splits.push_back({0, leaf(i), i + 1 == count ? leaf(count) : node(i + 1),
                        T(i / 2),
                        i % 2 ? Comparison::LessEqual : Comparison::Less,
                        MissingDirection::Right});
      values.push_back(i);
    }
    values.push_back(count);
    const Split<T> stump[] = {{1, leaf(0), leaf(1), T(0)}};
    const double two[] = {-1, 1};
    std::vector<Tree<T>> trees(9, Tree<T>{splits, values});
    trees[3] = {stump, two};
    trees.push_back({{}, std::span(two).first(1)});
    const ForestDescriptor<T> model{.trees = trees};
    const Forest scalar(model, Optimization::Scalar), indexed(model);
    EXPECT_GT(indexed.size_bytes(),
              Forest(model, Optimization::Throughput).size_bytes());
    VectorOutputSink sink;
    BinaryWriter writer(sink);
    indexed.serialize(writer);
    writer.finish();
    const auto bytes = sink.take();
    BinaryReader reader(bytes);
    const auto restored = Forest::deserialize(reader, Optimization::Balanced);
    const T data[] = {NAN, NAN, -INFINITY, 0,  INFINITY, 1,   -0.0, 0,   1,
                      2,   15,  -1,        16, 0,        255, 0,    256, 1};
    for (unsigned n : {1, 7, 8, 9}) {
      auto rows = std::span(data).first(2 * n);
      std::vector<double> expected(n), out(n);
      scalar.predict(rows, n, 2, expected);
      for (auto* forest : {&indexed, &restored}) {
        forest->predict(rows, n, 2, out);
        EXPECT_EQ(expected, out);
      }
    }
  }
}

TEST(DecisionForestOptimization, IneligibleShortIndexKeepsPackedScoring) {
  // A categorical split or more than 1,024 tiles prevents indexing. Keep
  // the remaining cuts identical to exercise narrow packed batches as well.
  const uint32_t categories[] = {0};
  for (int count : {32, 1024 * 31 + 1}) {
    std::vector<Split<float>> splits;
    std::vector<double> values(count + 1);
    for (int i = 0; i < count; ++i) {
      splits.push_back(
          {0, leaf(i), i + 1 == count ? leaf(count) : node(i + 1)});
    }
    if (count == 32) {
      splits.front().comparison = Comparison::In;
      splits.front().categories = categories;
    }
    values.back() = 42;
    std::vector<Tree<float>> trees(7,
                                   Tree<float>{{}, std::span(values).first(1)});
    trees.push_back({splits, values});
    const ForestDescriptor<float> model{.trees = trees};
    const DecisionForest<float> balanced(model),
        packed(model, Optimization::Throughput);
    EXPECT_EQ(balanced.size_bytes(), packed.size_bytes());
    const float rows[] = {1, 0, 1, 0, 1, 0, 1, 0, 1};
    EXPECT_EQ(balanced.predict(std::span(rows).first(1)), 42);
    std::array<double, 9> out;
    balanced.predict(rows, out.size(), 1, out);
    for (unsigned i = 0; i < out.size(); ++i) {
      EXPECT_EQ(out[i], rows[i] * 42);
    }
  }
}

TEST(DecisionForestOptimization, IndexPolicyIsIndependentOfSerializedModel) {
  using Forest = DecisionForest<double>;
  const Split<double> splits[] = {{0, leaf(1), leaf(0), 2}};
  const double values[] = {3, 5};
  const Tree<double> trees[] = {{splits, values}};
  const double bias[] = {1};
  const ForestDescriptor<double> model{
      .trees = trees, .bias = bias, .scale = 2};
  const Forest indexed(model), packed(model, Optimization::Throughput);
  EXPECT_LT(packed.size_bytes(), indexed.size_bytes());

  auto encode = [](const Forest& forest) {
    VectorOutputSink sink;
    BinaryWriter writer(sink);
    forest.serialize(writer);
    writer.finish();
    return sink.take();
  };
  const auto bytes = encode(indexed);
  EXPECT_EQ(bytes, encode(packed));
  BinaryReader reader(bytes);
  const auto loaded = Forest::deserialize(reader, Optimization::Throughput);
  std::span<const std::byte> remaining(bytes);
  const auto restored = Forest::deserialize(remaining, Optimization::Balanced);
  EXPECT_TRUE(remaining.empty());
  EXPECT_EQ(reader.position(), bytes.size());
  EXPECT_LT(loaded.size_bytes(), restored.size_bytes());
  const double rows[] = {2, 3};
  for (const Forest* forest : {&indexed, &packed, &loaded, &restored}) {
    EXPECT_EQ(forest->predict(std::span(rows).first(1)), 11);
    std::array<double, 2> out;
    for (auto mode : {Accumulation::Fast, Accumulation::Accurate}) {
      forest->predict(rows, 2, 1, out, mode);
      EXPECT_EQ(out, (std::array<double, 2>{11, 7}));
    }
    forest->predict_per_tree(rows, 2, 1, out);
    EXPECT_EQ(out, (std::array<double, 2>{5, 3}));
  }
}

TEST(DecisionForestOptimization, WideDomainsPreserveThresholdsAfterRestore) {
  // Exercise the packed column limit, then the optional bin-by-tree index
  // budget.
  for (size_t columns : {65, 128, 1}) {
    SCOPED_TRACE(columns);
    const double values[] = {1, 0};
    std::vector<Split<double>> splits(columns == 1 ? 2049 : columns);
    std::vector<Tree<double>> trees;
    for (uint32_t i = 0; i < splits.size(); ++i) {
      splits[i] = {columns == 1 ? 0u : i, leaf(0), leaf(1), double(i)};
      trees.push_back({std::span(splits).subspan(i, 1), values});
    }
    const DecisionForest<double> forest({.trees = trees});
    VectorOutputSink sink;
    BinaryWriter writer(sink);
    forest.serialize(writer);
    writer.finish();
    BinaryReader reader(sink.bytes());
    const auto restored = DecisionForest<double>::deserialize(reader);
    std::vector<double> row(columns, 32);
    for (const auto* model : {&forest, &restored}) {
      EXPECT_GE(model->size_bytes(), trees.size() * sizeof(values));
      EXPECT_EQ(model->predict(row), trees.size() - 32);
      std::vector<double> parts(trees.size());
      model->predict_per_tree(row, 1, columns, parts);
      for (size_t i = 0; i < parts.size(); ++i) {
        ASSERT_EQ(parts[i], i >= 32 ? 1 : 0) << i;
      }
    }
  }
}

TYPED_TEST(DecisionForestTest, ColumnLimitAppliesPerChannelAndFeatureKind) {
  using T = TypeParam;
  using Forest = DecisionForest<T>;
  const double values[] = {1, -1};
  std::array<Split<T>, 129> splits{};
  std::vector<Tree<T>> trees;
  for (uint32_t i = 0; i < splits.size(); ++i) {
    splits[i] = {i, leaf(0), leaf(1)};
    trees.push_back({std::span(splits).subspan(i, 1), values});
  }
  const ForestDescriptor<T> model{.trees = trees};
  EXPECT_THROW((Forest(model)), std::length_error);
  EXPECT_THROW(Forest(model, Optimization::Throughput), std::length_error);
  const Forest scalar(model, Optimization::Scalar);
  VectorOutputSink sink;
  BinaryWriter writer(sink);
  scalar.serialize(writer);
  writer.finish();
  BinaryReader reader(sink.bytes());
  EXPECT_THROW(Forest::deserialize(reader), std::length_error);
  ASSERT_EQ(reader.position(), 0u);
  EXPECT_THROW(Forest::deserialize(reader, Optimization::Throughput),
               std::length_error);
  ASSERT_EQ(reader.position(), 0u);
  const auto restored = Forest::deserialize(reader, Optimization::Scalar);
  EXPECT_EQ(reader.position(), sink.size_bytes());
  std::array<T, 129> row{};
  row.back() = 1;
  for (const auto* forest : {&scalar, &restored}) {
    EXPECT_EQ(forest->predict(row), 127);
    std::array<double, 129> parts{};
    forest->predict_per_tree(row, 1, row.size(), parts);
    EXPECT_EQ(parts.back(), -1);
  }

  trees.back().output = 1;
  const ForestDescriptor<T> grouped{.trees = trees, .output_count = 2};
  for (auto policy : {Optimization::Balanced, Optimization::Throughput}) {
    std::array<double, 2> out{};
    const Forest forest(grouped, policy);
    EXPECT_GE(forest.size_bytes(), trees.size() * sizeof(values));
    forest.predict(row, 1, row.size(), out);
    EXPECT_EQ(out, (std::array<double, 2>{128, -1}));
  }

  // A repeated numeric feature is free, but its categorical use adds a column.
  trees.back().output = 0;
  splits.back().feature = 0;
  EXPECT_EQ(Forest(model).predict(row), 129);
  const uint32_t ids[] = {0};
  splits.back().comparison = Comparison::In;
  splits.back().categories = ids;
  EXPECT_THROW((Forest(model)), std::length_error);
  EXPECT_THROW(Forest(model, Optimization::Throughput), std::length_error);
}

TYPED_TEST(DecisionForestTest, OwnsModelAndRoutesCategories) {
  using T = TypeParam;
  uint32_t ids[] = {0, 7, 65537};
  Split<T> splits[] = {
      {1, leaf(1), leaf(0), 0, Comparison::In, MissingDirection::Left, ids}};
  double values[] = {-2, 4};
  Tree<T> trees[] = {{splits, values, 0, 1, -3}};
  double bias[] = {5};
  const DecisionForest<T> forest({.trees = trees, .bias = bias, .scale = 0.5});
  ids[1] = 8;
  splits[0].feature = 0;
  values[1] = 42;
  trees[0].weight = 0;
  bias[0] = 0;

  const DecisionForestBase<DecisionForest<T>, T>& model = forest;
  EXPECT_EQ(model.feature_count(), 2u);
  EXPECT_EQ(model.tree_count(), 1u);
  EXPECT_EQ(model.output_count(), 1u);
  EXPECT_EQ(model.leaf_count(), 2u);
  EXPECT_GT(model.size_bytes(), 0u);
  EXPECT_THROW((void)model.predict(std::span<const T>{}),
               std::invalid_argument);

  const T inf = std::numeric_limits<T>::infinity();
  const T inputs[] = {NAN, 0, 7, 7.75, 65537, 8, -1, -inf, inf, T{0x1p32}};
  const std::array<double, 10> expected = {-1, -1, -1, -1, -1, 8, 8, 8, 8, 8};
  std::vector<T> rows;
  for (size_t i = 0; i < expected.size(); ++i) {
    const T row[] = {8, inputs[i], 0};
    EXPECT_EQ(model.predict(row), expected[i]) << i;
    rows.insert(rows.end(), {8, inputs[i], 0});
  }
  std::array<double, 10> out{};
  model.predict(rows, out.size(), 3, out);
  EXPECT_EQ(out, expected);
}

TYPED_TEST(DecisionForestTest, FastScalarAndBatchAcrossLaneBoundaries) {
  using T = TypeParam;
  const Split<T> splits[] = {
      {0, node(1), leaf(0), 1, Comparison::Less, MissingDirection::Right},
      {2, leaf(2), leaf(1)}};
  const double values[] = {5, -2, 3};
  const Split<T> stump[] = {{1, leaf(0), leaf(1), 1}};
  const double scores[] = {2, -4};
  const Tree<T> trees[] = {{splits, values, 0, 1, -2}, {stump, scores}};
  const DecisionForest<T> forest({.trees = trees});
  const T domain[] = {NAN,
                      -INFINITY,
                      -1,
                      0,
                      std::nextafter(T{1}, T{0}),
                      1,
                      std::nextafter(T{1}, T{2}),
                      INFINITY};
  std::vector<T> rows;
  std::vector<double> expected;
  for (T z : domain) {
    for (T y : domain) {
      for (T x : domain) {
        rows.insert(rows.end(), {x, y, z, T{99}});
        const double first = x < 1 ? (z > 0 ? -2 : 3) : 5;
        expected.push_back(-2 * first + (y > 1 ? -4 : 2));
        ASSERT_EQ(forest.predict(std::span(rows).last(4)), expected.back())
            << expected.size() - 1;
      }
    }
  }
  for (size_t n : {0,  1,  7,  8,   9,   15,  16,  17,  31,  32,  33,
                   63, 64, 65, 127, 128, 129, 255, 256, 257, 511, 512}) {
    SCOPED_TRACE(n);
    std::vector<double> out(n, NAN);
    forest.predict(std::span(rows).first(n * 4), n, 4, out, Accumulation::Fast);
    for (size_t i = 0; i < n; ++i) {
      ASSERT_EQ(out[i], expected[i]) << i;
    }
  }
}

TYPED_TEST(DecisionForestTest, MixedTreesPreserveSourceOrderAfterRestore) {
  using T = TypeParam;
  std::vector<uint32_t> ids{0, 7, 65537, 1000003};
  for (uint32_t i = 0; i < 513; ++i) {
    ids.push_back(0x80000000u + 256 * i);
  }
  ids.push_back(UINT32_MAX);
  const Split<T> member[] = {
      {0, leaf(1), leaf(0), 0, Comparison::In, MissingDirection::Left, ids}};
  const Split<T> strict[] = {
      {0, leaf(0), leaf(1), 7, Comparison::Less, MissingDirection::Right}};
  const Split<T> inclusive[] = {{0, leaf(0), leaf(1), 7}};

  // Each pair isolates equality at one cut. The final two leaves use the
  // same category set as the stump, but send missing values the other way.
  std::vector<Split<T>> wide;
  constexpr int cuts = 514;
  for (int i = 0; i < cuts / 2; ++i) {
    const T cut = static_cast<T>(i);
    wide.push_back({1, leaf(2 * i), node(2 * i + 1), cut, Comparison::Less,
                    MissingDirection::Right});
    wide.push_back({1, leaf(2 * i + 1), node(2 * i + 2), cut,
                    Comparison::LessEqual, MissingDirection::Right});
  }
  wide.push_back({0, leaf(cuts), leaf(cuts + 1), 0, Comparison::In,
                  MissingDirection::Right, ids});
  std::array<double, cuts + 2> values{};
  for (size_t i = 0; i < values.size(); ++i) {
    values[i] = 100 + i;
  }
  const double scores[] = {2, -3}, constant[] = {11}, bias[] = {-5};
  const Tree<T> trees[] = {{member, scores},
                           {wide, values, 0, 1, -2},
                           {strict, scores, 0, 1, 3},
                           {{}, constant},
                           {inclusive, scores, 0, 1, -4}};
  const DecisionForest<T> forest({.trees = trees, .bias = bias, .scale = 0.5});

  struct Category {
    T value;
    bool hit;
  };
  const Category cases[] = {{NAN, false},
                            {-INFINITY, false},
                            {-1, false},
                            {-0.5, true},
                            {0, true},
                            {6.75, false},
                            {7, true},
                            {7.75, true},
                            {8, false},
                            {65537.5, true},
                            {65538, false},
                            {1000003, true},
                            {T{0x80020000u}, true},
                            {T{0x80020100u}, false},
                            {T(UINT32_MAX), sizeof(T) == 8},
                            {T{0x1p32}, false},
                            {INFINITY, false}};
  std::vector<T> rows;
  std::vector<double> parts, totals;
  // Sample both ends of the spine without crossing every cut with every ID.
  for (int step = -1; step <= cuts; ++step) {
    if (step >= 16 && step < cuts - 20) {
      continue;
    }
    const T y = step == cuts ? NAN : T{0.5} * step;
    for (auto [x, hit] : cases) {
      rows.insert(rows.end(), {x, y, T{99}});
      const int index = step < cuts - 1 ? step + 1 : cuts + !hit;
      const double expected[] = {hit || std::isnan(x) ? -3. : 2.,
                                 -2. * (100 + index), x < 7 ? 6. : -9., 11.,
                                 x > 7 ? 12. : -8.};
      double sum = 0;
      for (double score : expected) {
        parts.push_back(score);
        sum += score;
      }
      totals.push_back(-5 + 0.5 * sum);
    }
  }
  auto check = [&](const DecisionForest<T>& model) {
    ASSERT_EQ(model.tree_count(), 5u);
    EXPECT_EQ(model.leaf_count(), cuts + 9u);
    const size_t sizes[] = {256, 257, 511, 513, totals.size()};
    for (size_t n : sizes) {
      SCOPED_TRACE(n);
      const auto input = std::span(rows).first(n * 3);
      std::vector<double> contributions(n * 5, NAN);
      model.predict_per_tree(input, n, 3, contributions);
      for (size_t i = 0; i < contributions.size(); ++i) {
        ASSERT_EQ(contributions[i], parts[i])
            << "row " << i / 5 << " tree " << i % 5;
      }
      for (auto mode : {Accumulation::Fast, Accumulation::Accurate}) {
        std::vector<double> out(n, NAN);
        model.predict(input, n, 3, out, mode);
        for (size_t i = 0; i < n; ++i) {
          ASSERT_EQ(out[i], totals[i]) << i;
        }
        EXPECT_EQ(model.predict(input.last(3), mode), totals[n - 1]);
      }
    }
  };
  check(forest);
  VectorOutputSink sink;
  BinaryWriter writer(sink);
  forest.serialize(writer);
  writer.finish();
  BinaryReader reader(sink.bytes());
  check(DecisionForest<T>::deserialize(reader));
  EXPECT_EQ(reader.position(), sink.size_bytes());
}

TYPED_TEST(DecisionForestTest, AccurateRecoversCancelledUnit) {
  using T = TypeParam;
  const double a[] = {1e16}, b[] = {1}, c[] = {-1e16};
  const Tree<T> trees[] = {{{}, a}, {{}, b}, {{}, c}};
  const DecisionForest<T> forest({.trees = trees});
  constexpr auto accurate = Accumulation::Accurate;
  const std::span<const T> empty;
  EXPECT_EQ(forest.predict(empty, accurate), 1);
  std::vector<double> out(65, NAN);
  forest.predict(empty, out.size(), 0, out, accurate);
  EXPECT_EQ(out, std::vector<double>(out.size(), 1));
}

TYPED_TEST(DecisionForestTest, AccurateCarriesCorrectionsAcrossTreeBlocks) {
  using T = TypeParam;
  const double large[] = {1e16}, unit[] = {1};
  std::vector<Tree<T>> trees(67, Tree<T>{{}, unit});
  trees.front() = {{}, large};
  trees.back() = {{}, large, 0, 1, -1};
  constexpr auto accurate = Accumulation::Accurate;
  const DecisionForest<T> constants({.trees = trees});
  EXPECT_EQ(constants.predict(std::span<const T>{}, accurate), 65);
  std::vector<double> out(259, NAN);
  constants.predict({}, out.size(), 0, out, accurate);
  EXPECT_EQ(out, std::vector<double>(out.size(), 65));

  const uint32_t ids[] = {7, 65537};
  const Split<T> left[] = {
      {0, leaf(0), leaf(1), 0, Comparison::In, MissingDirection::Left, ids}};
  const Split<T> right[] = {
      {0, leaf(0), leaf(1), 0, Comparison::In, MissingDirection::Right, ids}};
  const double big[] = {1e16, -1e16};
  const double small[] = {1, -1};
  auto alternating = trees;
  alternating.front() = {left, big};
  alternating.back() = {left, big, 0, 1, -1};
  for (size_t i = 1; i + 1 < alternating.size(); ++i) {
    alternating[i] = {i % 2 ? std::span(left) : std::span(right), small};
  }
  const DecisionForest<T> categorical({.trees = alternating});
  const T inputs[] = {NAN, 7.5, 65537, -1, 8};
  const double expected[] = {1, 65, 65, -65, -65};
  std::vector<T> rows(259);
  for (size_t i = 0; i < rows.size(); ++i) {
    rows[i] = inputs[i % 5];
  }
  categorical.predict(rows, rows.size(), 1, out, accurate);
  for (size_t i = 0; i < rows.size(); ++i) {
    ASSERT_EQ(out[i], expected[i % 5]) << i;
  }

  const Split<T> split[] = {{0, leaf(0), leaf(1)}};
  const double vector_pair[] = {1e16, -1e16, -1e16, 1e16};
  trees.front() = {split, vector_pair, 0, 2};
  trees.back() = {split, vector_pair, 0, 2, -1};
  trees[33] = {split, small, 1};
  const DecisionForest<T> multi({.trees = trees, .output_count = 2},
                                Optimization::Scalar);
  std::vector<double> scores(rows.size() * 2, NAN);
  multi.predict(rows, rows.size(), 1, scores, accurate);
  for (size_t i = 0; i < rows.size(); ++i) {
    ASSERT_EQ(scores[2 * i], 64) << i;
    ASSERT_EQ(scores[2 * i + 1], rows[i] > 0 ? -1 : 1) << i;
  }
}

TYPED_TEST(DecisionForestTest,
           InterleavedScalarTreesKeepSourceOrderAcrossTails) {
  using T = TypeParam;
  using Forest = DecisionForest<T>;
  const uint32_t ids[] = {7};
  const Split<T> numeric[] = {{0, leaf(0), leaf(1), 1}};
  const Split<T> category[] = {
      {1, leaf(0), leaf(1), 0, Comparison::In, MissingDirection::Right, ids}};
  const double values[] = {2, -3}, constant[] = {5};
  const Tree<T> trees[] = {{numeric, values, 2, 1, -2},
                           {category, values, 0, 1, 3},
                           {{}, constant, 2, 1, 0.5},
                           {numeric, values, 1, 1, 4},
                           {numeric, values, 0, 1, -1}};
  const double bias[] = {10, 20, 30, 40};
  const ForestDescriptor<T> model{
      .trees = trees, .output_count = 4, .bias = bias, .scale = 0.5};
  std::vector<T> rows;
  std::vector<double> totals, parts;
  for (size_t i = 0; i < 513; ++i) {
    const T x = i % 2 ? 1 : 2;
    const T y = i % 3 ? 7 : NAN;
    rows.insert(rows.end(), {x, y, T{99}});
    const double a = x <= 1 ? 2 : -3;
    const double b = y == 7 ? 2 : -3;
    parts.insert(parts.end(), {-2 * a, 3 * b, 2.5, 4 * a, -a});
    totals.insert(totals.end(), {10 + 0.5 * (3 * b - a), 20 + 2 * a,
                                 30 + 0.5 * (2.5 - 2 * a), 40});
  }
  auto check = [&](const Forest& forest) {
    EXPECT_EQ(forest.tree_count(), 5u);
    EXPECT_EQ(forest.output_count(), 4u);
    EXPECT_EQ(forest.leaf_count(), 9u);
    EXPECT_THROW((void)forest.predict(std::span(rows).first(3)),
                 std::invalid_argument);
    for (size_t n : {0, 1, 17, 255, 256, 257, 513}) {
      SCOPED_TRACE(n);
      const auto input = std::span(rows).first(3 * n);
      std::vector<double> contributions(5 * n, NAN);
      forest.predict_per_tree(input, n, 3, contributions);
      for (size_t i = 0; i < contributions.size(); ++i) {
        ASSERT_EQ(contributions[i], parts[i]) << i;
      }
      for (auto mode : {Accumulation::Fast, Accumulation::Accurate}) {
        std::vector<double> out(4 * n, NAN);
        forest.predict(input, n, 3, out, mode);
        for (size_t i = 0; i < out.size(); ++i) {
          ASSERT_EQ(out[i], totals[i]) << i;
        }
      }
    }
  };
  const Forest forest(model);
  check(forest);
  VectorOutputSink sink;
  BinaryWriter writer(sink);
  forest.serialize(writer);
  writer.finish();
  for (auto policy : {Optimization::Balanced, Optimization::Throughput,
                      Optimization::Scalar}) {
    SCOPED_TRACE(static_cast<int>(policy));
    BinaryReader reader(sink.bytes());
    check(Forest::deserialize(reader, policy));
    EXPECT_EQ(reader.position(), sink.size_bytes());
  }
}

TYPED_TEST(DecisionForestTest, EmptyAndNonfiniteScores) {
  using Forest = DecisionForest<TypeParam>;
  const double values[] = {INFINITY};
  const Tree<TypeParam> trees[] = {{{}, values}};
  for (auto policy : {Optimization::Scalar, Optimization::Throughput}) {
    const Forest empty(ForestDescriptor<TypeParam>{}, policy);
    const Forest constant({.trees = trees}, policy);
    EXPECT_GE(constant.size_bytes(), sizeof(double));
    for (auto mode : {Accumulation::Fast, Accumulation::Accurate}) {
      EXPECT_EQ(empty.predict({}, mode), 0);
      EXPECT_EQ(constant.predict({}, mode), INFINITY);
    }
    constant.predict({}, 0, 0, {});
  }
}

TYPED_TEST(DecisionForestTest, CategoricalBinsAcrossPolicies) {
  using T = TypeParam;
  const uint32_t first[] = {0, 3}, second[] = {1, 3};
  const Split<T> a[] = {
      {0, leaf(0), leaf(1), 0, Comparison::In, MissingDirection::Left, first}};
  const Split<T> b[] = {{0, leaf(0), leaf(1), 0, Comparison::In,
                         MissingDirection::Right, second}};
  const double values[] = {1, 0};
  const Tree<T> trees[] = {{a, values}, {b, values, 0, 1, 2}};
  const T probes[] = {0, 1, 2, 3, NAN, -1, 4, -0.5};
  const double expected[] = {1, 2, 0, 3, 1, 0, 0, 1};
  std::array<T, 256> rows;
  for (size_t i = 0; i < rows.size(); ++i) {
    rows[i] = probes[i % 8];
  }
  for (auto policy : {Optimization::Balanced, Optimization::Throughput,
                      Optimization::Scalar}) {
    const DecisionForest<T> forest({.trees = trees}, policy);
    std::array<double, 256> out;
    forest.predict(rows, rows.size(), 1, out);
    for (size_t i = 0; i < rows.size(); ++i) {
      EXPECT_EQ(out[i], expected[i % 8]);
      EXPECT_EQ(forest.predict(std::span(rows).subspan(i, 1)), expected[i % 8]);
    }
  }
}

TEST(DecisionForestOptimization, SparseCategoriesSurvivePackedExport) {
  // Cross a 64-bit bitmap word in the high byte of a two-byte rank.
  for (unsigned count : {3, 16385}) {
    std::vector<uint32_t> ids;
    for (unsigned i = 0; i < count; ++i) {
      ids.push_back(1024 + 2 * i);
    }
    const Split<float> splits[] = {
        {0, leaf(0), leaf(1), 0, Comparison::In, MissingDirection::Left, ids}};
    const double values[] = {1, 0};
    const Tree<float> trees[] = {{splits, values},
                                 {{}, std::span(values).last(1)}};
    const DecisionForest<float> forest({.trees = trees},
                                       Optimization::Throughput);
    VectorOutputSink sink;
    BinaryWriter writer(sink);
    forest.serialize(writer);
    writer.finish();
    BinaryReader reader(sink.bytes());
    const auto loaded =
        DecisionForest<float>::deserialize(reader, Optimization::Throughput);
    const float rows[] = {1024, 1025, float(ids.back()), NAN};
    std::array<double, 4> out;
    loaded.predict(rows, 4, 1, out);
    EXPECT_EQ(out, (std::array<double, 4>{1, 0, 1, 1}));
  }
}

TEST(DecisionForestOptimization, MaskBudgetFallsBackToPackedScoring) {
  // 65,536 categories times 65 trees needs more than 16 MiB of 32-bit masks.
  std::vector<uint32_t> ids(65536);
  for (uint32_t i = 0; i < ids.size(); ++i) {
    ids[i] = i;
  }
  const Split<float> split[] = {
      {0, leaf(0), leaf(1), 0, Comparison::In, MissingDirection::Right, ids}};
  const double values[] = {1, 0};
  const double bias[] = {3};
  std::vector<Tree<float>> trees(65,
                                 Tree<float>{{}, std::span(values).last(1)});
  trees.front() = {split, values};
  const ForestDescriptor<float> model{.trees = trees, .bias = bias};
  const DecisionForest<float> balanced(model),
      packed(model, Optimization::Throughput);
  EXPECT_EQ(balanced.size_bytes(), packed.size_bytes());
  const float rows[] = {65535, 65536, NAN};
  std::array<double, 3> out;
  balanced.predict(rows, 3, 1, out);
  EXPECT_EQ(out, (std::array<double, 3>{4, 3, 3}));
}

TEST(DecisionForestOptimization, AccurateConstantBlocks) {
  for (double value : {0., std::numeric_limits<double>::infinity()}) {
    std::vector<Tree<float>> trees(65, Tree<float>{{}, {&value, 1}});
    const DecisionForest<float> forest({.trees = trees});
    std::array<double, 16> out;
    forest.predict({}, out.size(), 0, out, Accumulation::Accurate);
    for (double score : out) {
      EXPECT_EQ(score, value);
    }
  }
}

TYPED_TEST(DecisionForestTest, EmptyForestReturnsOnlyBias) {
  const double bias[] = {3, -7};
  const DecisionForest<TypeParam> forest(
      {.output_count = 2, .bias = bias, .scale = 4});
  EXPECT_EQ(forest.tree_count(), 0u);
  EXPECT_EQ(forest.leaf_count(), 0u);
  for (size_t n : {0, 257}) {
    forest.predict_per_tree({}, n, 0, {});
    for (auto mode : {Accumulation::Fast, Accumulation::Accurate}) {
      std::vector<double> out(2 * n, NAN);
      forest.predict({}, n, 0, out, mode);
      for (size_t i = 0; i < n; ++i) {
        ASSERT_EQ(out[2 * i], bias[0]);
        ASSERT_EQ(out[2 * i + 1], bias[1]);
      }
    }
  }
}

template <class T>
DecisionForest<T> MultiOutputForest(
    Optimization policy = Optimization::Scalar) {
  const uint32_t ids[] = {2, 13};
  const Split<T> splits[] = {
      {0, leaf(0), leaf(1), 0, Comparison::In, MissingDirection::Right, ids}};
  const double values[] = {1, 2, 3, 4, 5, 6};
  const double constant[] = {7};
  const Tree<T> trees[] = {{splits, values, 0, 3, 2}, {{}, constant, 1, 1, -1}};
  const double bias[] = {10, 20, 30};
  return DecisionForest<T>({trees, 2, 3, bias, 0.5}, policy);
}

constexpr std::array<double, 6> kTotals{11, 18.5, 33, 14, 21.5, 36};
constexpr std::array<double, 8> kContributions{2, 4, 6, -7, 8, 10, 12, -7};

template <class T>
void CheckMultiOutput(const DecisionForest<T>& forest) {
  EXPECT_EQ(forest.feature_count(), 2u);
  EXPECT_EQ(forest.tree_count(), 2u);
  EXPECT_EQ(forest.leaf_count(), 3u);
  EXPECT_EQ(forest.output_count(), 3u);
  const T rows[] = {13, 0, NAN, 2};
  for (auto mode : {Accumulation::Fast, Accumulation::Accurate}) {
    std::array<double, 6> out;
    out.fill(NAN);
    forest.predict(rows, 2, 2, out, mode);
    EXPECT_EQ(out, kTotals);
  }
  std::array<double, 8> parts;
  parts.fill(NAN);
  forest.predict_per_tree(rows, 2, 2, parts);
  EXPECT_EQ(parts, kContributions);
  EXPECT_TRUE(
      std::ranges::equal(forest.tree_output_offsets(), std::array{0u, 3u, 4u}));
  EXPECT_TRUE(std::ranges::equal(forest.tree_outputs(), std::array{0u, 1u}));
  std::array<double, 6> prefix;
  forest.predict_per_tree(rows, 2, 2, prefix, 1);
  EXPECT_EQ(prefix, (std::array<double, 6>{2, 4, 6, 8, 10, 12}));
  forest.predict(rows, 2, 2, prefix, Accumulation::Accurate, 1);
  EXPECT_EQ(prefix, (std::array<double, 6>{11, 22, 33, 14, 25, 36}));
}

TYPED_TEST(DecisionForestTest, SourcePrefixesAndFusion) {
  using T = TypeParam;
  const Split<T> split[] = {{0, leaf(0), leaf(1), 0}};
  const double values[] = {3, -5};
  const double bias[] = {4, -2};
  std::vector<T> rows(257);
  for (size_t r = 0; r < rows.size(); ++r) {
    rows[r] = T(r % 2);
  }
  for (unsigned d : {1, 2}) {
    std::vector<Tree<T>> trees;
    for (unsigned i = 0; i < 133; ++i) {
      trees.push_back({split, values, (i + 1) % d, 1, double(i % 5) - 2});
    }
    for (auto policy : {Optimization::Balanced, Optimization::Throughput,
                        Optimization::Scalar}) {
      for (bool fused : {false, true}) {
        const DecisionForest<T> forest(
            {trees, 1, d, std::span(bias).first(d), -0.5, fused}, policy);
        EXPECT_EQ(forest.fuse_weights(), fused);
        EXPECT_EQ(forest.scale(), -0.5);
        ASSERT_EQ(forest.tree_output_offsets().size(), trees.size() + 1);
        ASSERT_EQ(forest.weights().size(), trees.size());
        ASSERT_EQ(forest.tree_outputs().size(), trees.size());
        forest.with_descriptor([&](ForestDescriptor<T> model) {
          EXPECT_EQ(model.fuse_weights, fused);
          ASSERT_EQ(model.trees.size(), trees.size());
          for (size_t i = 0; i < trees.size(); ++i) {
            EXPECT_EQ(forest.tree_output_offsets()[i], i);
            EXPECT_EQ(forest.tree_outputs()[i], trees[i].output);
            EXPECT_EQ(forest.weights()[i], fused ? 1 : trees[i].weight);
            EXPECT_EQ(model.trees[i].weight, forest.weights()[i]);
            EXPECT_EQ(model.trees[i].output, trees[i].output);
            if (!fused && !trees[i].weight) {
              EXPECT_TRUE(
                  std::ranges::is_permutation(model.trees[i].leaves, values));
            }
          }
        });
        for (size_t k : {0, 1, 3, 31, 32, 33, 63, 64, 65, 129, 133}) {
          std::vector<double> parts(rows.size() * k, NAN),
              totals(rows.size() * d, NAN), expected;
          forest.predict_per_tree(rows, rows.size(), 1, parts, k);
          for (size_t r = 0; r < rows.size(); ++r) {
            double sum[2]{};
            for (size_t i = 0; i < k; ++i) {
              const auto raw = values[r % 2];
              ASSERT_EQ(parts[r * k + i], fused ? raw * trees[i].weight : raw);
              sum[trees[i].output] += parts[r * k + i] * forest.weights()[i];
            }
            for (unsigned j = 0; j < d; ++j) {
              expected.push_back(bias[j] - 0.5 * sum[j]);
            }
          }
          for (auto mode : {Accumulation::Fast, Accumulation::Accurate}) {
            forest.predict(rows, rows.size(), 1, totals, mode, k);
            EXPECT_EQ(totals, expected) << k;
          }
        }
        EXPECT_THROW(forest.predict({}, 0, 1, {}, Accumulation::Fast, 134),
                     std::invalid_argument);
        EXPECT_THROW(forest.predict_per_tree({}, 0, 1, {}, 134),
                     std::invalid_argument);
      }
    }
  }
}

TYPED_TEST(DecisionForestTest, WeightedVectorAndSingleChannelTrees) {
  EXPECT_THROW(MultiOutputForest<TypeParam>(Optimization::Balanced),
               std::length_error);
  EXPECT_THROW(MultiOutputForest<TypeParam>(Optimization::Throughput),
               std::length_error);
  CheckMultiOutput(MultiOutputForest<TypeParam>());
}

TEST(DecisionForestValidation, ChildIndicesMustFitSignedEncoding) {
  EXPECT_EQ(node(INT32_MAX), INT32_MAX);
  EXPECT_EQ(leaf(INT32_MAX), INT32_MIN);
  EXPECT_THROW((void)node(size_t{INT32_MAX} + 1), std::invalid_argument);
  EXPECT_THROW((void)leaf(size_t{INT32_MAX} + 1), std::invalid_argument);
}

TYPED_TEST(DecisionForestTest, RejectsInvalidModels) {
  using T = TypeParam;
  using Forest = DecisionForest<T>;
  const double values[] = {1, 2};
  Split<T> splits[] = {{1, leaf(0), leaf(1)}};
  Tree<T> trees[] = {{splits, values}};
  const uint32_t ids[] = {7};
  EXPECT_THROW(Forest({.trees = trees}, static_cast<Optimization>(255)),
               std::invalid_argument);
  splits[0].feature = UINT32_MAX;
  EXPECT_THROW((Forest({.trees = trees})), std::invalid_argument);
  splits[0].feature = 1;
  splits[0].comparison = static_cast<Comparison>(255);
  EXPECT_THROW((Forest({.trees = trees})), std::invalid_argument);
  splits[0].comparison = Comparison::LessEqual;
  splits[0].missing = static_cast<MissingDirection>(255);
  EXPECT_THROW((Forest({.trees = trees})), std::invalid_argument);
  splits[0].missing = MissingDirection::Left;
  splits[0].categories = ids;
  EXPECT_THROW((Forest({.trees = trees})), std::invalid_argument);
  splits[0].categories = {};
  const Split<T> disconnected[] = {{0, leaf(0), leaf(1)},
                                   {1, leaf(1), leaf(2)}};
  const double scores[] = {1, 2, 3};
  const Tree<T> unreachable[] = {{disconnected, scores}};
  EXPECT_THROW((Forest({.trees = unreachable})), std::invalid_argument);
  EXPECT_THROW((Forest({.trees = trees, .feature_count = 1})),
               std::invalid_argument);
  EXPECT_THROW((Forest({.trees = trees, .output_count = 0})),
               std::invalid_argument);
  EXPECT_THROW((Forest({.trees = trees, .bias = values})),
               std::invalid_argument);
  for (auto child : {node(0), node(1), leaf(0), leaf(2)}) {
    splits[0].right = child;
    EXPECT_THROW((Forest({.trees = trees})), std::invalid_argument) << child;
  }
  splits[0].right = leaf(1);
  splits[0].threshold = NAN;
  EXPECT_THROW((Forest({.trees = trees})), std::invalid_argument);
  splits[0].threshold = 0;
  trees[0].output = 1;
  EXPECT_THROW((Forest({.trees = trees})), std::invalid_argument);
  trees[0].output = 0;
  trees[0].output_count = 0;
  EXPECT_THROW((Forest({.trees = trees})), std::invalid_argument);
  trees[0].output_count = 2;
  EXPECT_THROW((Forest({.trees = trees})), std::invalid_argument);
  trees[0].leaves = scores;
  EXPECT_THROW((Forest({.trees = trees, .output_count = 2})),
               std::invalid_argument);
  trees[0].leaves = values;
  for (auto policy : {Optimization::Balanced, Optimization::Throughput,
                      Optimization::Scalar}) {
    EXPECT_THROW(Forest({.trees = trees, .output_count = 2}, policy),
                 std::invalid_argument);
  }
  trees[0].output_count = 1;
  trees[0].leaves = std::span(values).first(1);
  EXPECT_THROW((Forest({.trees = trees})), std::invalid_argument);
}

TYPED_TEST(DecisionForestTest, RejectsInvalidShapes) {
  const auto forest = MultiOutputForest<TypeParam>();
  const TypeParam rows[4]{};
  std::array<double, 6> out{};
  std::array<double, 8> parts{};
  EXPECT_THROW((void)forest.predict(rows), std::invalid_argument);
  const size_t huge = std::numeric_limits<size_t>::max() / 2 + 1;
  EXPECT_THROW(forest.predict({}, 2, huge, out), std::invalid_argument);
  EXPECT_THROW(forest.predict_per_tree({}, 2, huge, parts),
               std::invalid_argument);
  EXPECT_THROW(forest.predict(std::span(rows).first(2), 2, 1, out),
               std::invalid_argument);
  EXPECT_THROW(forest.predict_per_tree(std::span(rows).first(2), 2, 1, parts),
               std::invalid_argument);
  for (size_t n : {3, 5}) {
    const std::vector<TypeParam> wrong(n);
    EXPECT_THROW(forest.predict(wrong, 2, 2, out), std::invalid_argument);
    EXPECT_THROW(forest.predict_per_tree(wrong, 2, 2, parts),
                 std::invalid_argument);
  }
  for (int delta : {-1, 1}) {
    std::vector<double> totals(6 + delta), contributions(8 + delta);
    EXPECT_THROW(forest.predict(rows, 2, 2, totals), std::invalid_argument);
    EXPECT_THROW(forest.predict_per_tree(rows, 2, 2, contributions),
                 std::invalid_argument);
  }
}

#if defined(__cpp_lib_mdspan) && __cpp_lib_mdspan >= 202207L
TYPED_TEST(DecisionForestTest, MdspanChecksIndividualExtents) {
  using Matrix = std::mdspan<double, std::dextents<size_t, 2>>;
  const auto forest = MultiOutputForest<TypeParam>();
  const TypeParam rows[] = {2, 0, 1, 0};
  std::mdspan<const TypeParam, std::dextents<size_t, 2>> input(rows, 2, 2);
  std::array<double, 6> out{};
  std::array<double, 8> parts{};
  forest.predict(input, Matrix(out.data(), 2, 3), Accumulation::Accurate);
  forest.predict_per_tree(input, Matrix(parts.data(), 2, 4));
  EXPECT_EQ(out, kTotals);
  EXPECT_EQ(parts, kContributions);
  using ColumnMajor =
      std::mdspan<double, std::dextents<size_t, 2>, std::layout_left>;
  out.fill(NAN);
  forest.predict(input, ColumnMajor(out.data(), 2, 3));
  EXPECT_EQ(out, (std::array<double, 6>{11, 14, 18.5, 21.5, 33, 36}));
  EXPECT_THROW(forest.predict(input, Matrix(out.data(), 3, 2)),
               std::invalid_argument);
  EXPECT_THROW(forest.predict_per_tree(input, Matrix(parts.data(), 4, 2)),
               std::invalid_argument);
}
#endif

TEST(DecisionForestSerialization, RejectInvalidBiasBeforeWriting) {
  VectorOutputSink sink;
  BinaryWriter writer(sink);
  const double bias[] = {1, 2};
  EXPECT_THROW(detail::WriteForest<float>(writer, {.output_count = 0}),
               std::invalid_argument);
  EXPECT_THROW(detail::WriteForest<float>(writer, {.bias = bias}),
               std::invalid_argument);
  EXPECT_EQ(writer.size_bytes(), 0u);
  detail::WriteForest<float>(writer, {});
  writer.finish();
  BinaryReader reader(sink.bytes());
  EXPECT_EQ(DecisionForest<float>::deserialize(reader).predict({}), 0);
}

TYPED_TEST(DecisionForestTest, MalformedPayloadLeavesReaderAtSecondFrame) {
  using Forest = DecisionForest<TypeParam>;
  const auto forest = MultiOutputForest<TypeParam>();
  VectorOutputSink sink;
  BinaryWriter writer(sink);
  forest.serialize(writer);
  const size_t start = writer.size_bytes();
  forest.serialize(writer);
  writer.finish();
  auto bytes = sink.take();
  BinaryReader reader(bytes);
  try {
    Forest::deserialize(reader, static_cast<Optimization>(255));
    FAIL() << "Accepted an invalid optimization";
  } catch (const SerializationError&) {
    FAIL() << "A caller option is not a corrupt frame";
  } catch (const std::invalid_argument&) {
    EXPECT_EQ(reader.position(), 0u);
  }
  CheckMultiOutput(Forest::deserialize(reader, Optimization::Scalar));
  ASSERT_EQ(reader.position(), start);
  EXPECT_THROW(Forest::deserialize(reader), std::length_error);
  ASSERT_EQ(reader.position(), start);
  EXPECT_THROW(Forest::deserialize(reader, Optimization::Throughput),
               std::length_error);
  ASSERT_EQ(reader.position(), start);

  // Frame header, threshold width, feature count, then output count.
  const size_t outputs = start + 24 + 1 + 8;
  // Output count, scale, three biases, two category IDs and one split.
  const size_t tags =
      outputs + 5 * 8 + (8 + 2 * 4) + 8 + 12 + sizeof(TypeParam);
  const size_t categories = tags + 2;
  const size_t first_tree = categories + 8 + (8 + 7 * 8) + 8;
  // The frame is structurally valid but its split references a missing feature.
  const size_t feature = tags - sizeof(TypeParam) - 12;
  const auto saved = bytes.at(feature);
  bytes[feature] = std::byte{255};
  try {
    Forest::deserialize(reader, Optimization::Scalar);
    FAIL() << "Accepted an out-of-range feature";
  } catch (const SerializationError& error) {
    EXPECT_EQ(error.byte_offset(), start);
  }
  ASSERT_EQ(reader.position(), start);
  bytes[feature] = saved;
  auto reject = [&](size_t offset, std::byte value) {
    SCOPED_TRACE(offset);
    const auto original = bytes.at(offset);
    bytes[offset] = value;
    EXPECT_THROW(Forest::deserialize(reader, Optimization::Scalar),
                 SerializationError);
    EXPECT_EQ(reader.position(), start);
    bytes[offset] = original;
  };
  reject(start + 24, std::byte{0});  // Wrong threshold width.
  reject(outputs, std::byte{0});
  reject(outputs, std::byte{255});  // Bias array exceeds frame.
  reject(tags, std::byte{255});
  reject(tags + 1, std::byte{255});
  reject(categories, std::byte{3});      // Overrun category storage.
  reject(categories, std::byte{1});      // Leave one category unused.
  reject(first_tree + 8, std::byte{5});  // Incomplete vector leaf.
  reject(first_tree, std::byte{2});
  reject(first_tree + 8, std::byte{255});
  reject(first_tree + 16, std::byte{3});
  reject(first_tree + 20, std::byte{0});
  reject(first_tree + 20, std::byte{4});
  reject(first_tree + 8, std::byte{0});
  CheckMultiOutput(Forest::deserialize(reader, Optimization::Scalar));
}

TYPED_TEST(DecisionForestTest, SerializationConsumesOneFrameAndRollsBack) {
  using Forest = DecisionForest<TypeParam>;
  const auto forest = MultiOutputForest<TypeParam>();
  VectorOutputSink sink;
  BinaryWriter writer(sink);
  forest.serialize(writer);
  const size_t first = writer.size_bytes();
  forest.serialize(writer);
  writer.finish();
  ASSERT_GT(sink.size_bytes(), first);
  BinaryReader reader(sink.bytes().first(sink.size_bytes() - 1));
  CheckMultiOutput(Forest::deserialize(reader, Optimization::Scalar));
  ASSERT_EQ(reader.position(), first);
  EXPECT_THROW(Forest::deserialize(reader, Optimization::Scalar),
               std::invalid_argument);
  EXPECT_EQ(reader.position(), first);

  auto bytes = sink.take();
  bytes.front() ^= std::byte{1};
  std::span<const std::byte> remaining(bytes);
  EXPECT_THROW(Forest::deserialize(remaining, Optimization::Scalar),
               std::invalid_argument);
  EXPECT_EQ(remaining.data(), bytes.data());
  EXPECT_EQ(remaining.size(), bytes.size());
}

}  // namespace
}  // namespace pixie::decision_tree
