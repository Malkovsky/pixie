#include <gtest/gtest.h>
#include <pixie/decision_tree/oblivious.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

namespace pixie::decision_tree {
namespace {

template <class T>
class ObliviousVector : public testing::Test {};
using FeatureTypes = testing::Types<float, double>;
TYPED_TEST_SUITE(ObliviousVector, FeatureTypes);

TYPED_TEST(ObliviousVector, SourceOrderAndFusion) {
  using T = TypeParam;
  const ObliviousLevel<T> levels[] = {
      {0, 0, Comparison::Less, MissingDirection::Right}, {1, 2}};
  const double leaves[] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12};
  const double constant[] = {7, -4, 5};
  const double bias[] = {3, 5, -1};
  const ObliviousTree<T> trees[] = {
      {levels, leaves, -2}, {{}, constant, 0}, {{}, constant, 0.5}};
  constexpr auto nan = std::numeric_limits<T>::quiet_NaN();
  // The four input rows select leaves 0 through 3, respectively.
  const T input[] = {-1, 2, -T{0}, nan, -1, 3, nan, 3};
  for (bool fuse : {false, true}) {
    const ObliviousForest<T> forest(trees, bias, -0.5, fuse);
    EXPECT_EQ(forest.output_count(), 3u);
    EXPECT_EQ(forest.leaf_count(), 6u);
    EXPECT_EQ(forest.fuse_weights(), fuse);
    EXPECT_EQ(forest.scale(), -0.5);
    EXPECT_TRUE(std::ranges::equal(forest.bias(), bias));
    EXPECT_TRUE(std::ranges::equal(forest.tree_output_offsets(),
                                   std::array{0u, 3u, 6u, 9u}));
    EXPECT_TRUE(
        std::ranges::equal(forest.tree_outputs(), std::array{0u, 0u, 0u}));
    bool visited = false;
    forest.with_trees([&](std::span<const ObliviousTree<T>> views) {
      visited = true;
      ASSERT_EQ(views.size(), 3u);
      ASSERT_EQ(views[0].levels.size(), 2u);
      EXPECT_EQ(views[0].levels[0].missing, MissingDirection::Right);
      for (std::size_t t = 0; t < views.size(); ++t) {
        EXPECT_EQ(views[t].weight, fuse ? 1 : trees[t].weight);
        EXPECT_EQ(forest.weights()[t], views[t].weight);
        ASSERT_EQ(views[t].leaves.size(), trees[t].leaves.size());
        for (std::size_t j = 0; j < views[t].leaves.size(); ++j) {
          EXPECT_EQ(views[t].leaves[j],
                    trees[t].leaves[j] * (fuse ? trees[t].weight : 1));
        }
      }
    });
    EXPECT_TRUE(visited);
    for (std::size_t k = 0; k <= 3; ++k) {
      std::vector<double> per(12 * k, 99);
      forest.predict_per_tree(input, 4, 2, per, k);
      for (auto mode : {Accumulation::Fast, Accumulation::Accurate}) {
        double out[12];
        forest.predict(input, 4, 2, out, mode, k);
        for (std::size_t j = 0; j < 12; ++j) {
          const auto d = j % 3;
          double sum = 0;
          for (std::size_t t = 0; t < k; ++t) {
            const auto value = t == 0 ? leaves[j] : constant[d];
            EXPECT_EQ(per[(j / 3 * k + t) * 3 + d],
                      value * (fuse ? trees[t].weight : 1));
            sum += value * trees[t].weight;
          }
          EXPECT_EQ(out[j], bias[d] - 0.5 * sum);
        }
      }
    }
  }
}

TYPED_TEST(ObliviousVector, ScalarPrefixesAndBatchTails) {
  using T = TypeParam;
  const ObliviousLevel<T> level[] = {{0, 0}};
  const double leaves[] = {-1, 3}, bias[] = {5};
  std::vector<ObliviousTree<T>> trees(65, {level, leaves});
  for (std::size_t i = 0; i < trees.size(); ++i) {
    trees[i].weight = i + 1;
  }
  std::array<T, 83> input;
  for (std::size_t r = 0; r < input.size(); ++r) {
    input[r] = r % 2;
  }
  for (bool fuse : {false, true}) {
    const ObliviousForest<T> forest(trees, bias, 2, fuse);
    for (unsigned k : {0, 1, 2, 3, 15, 16, 17, 31, 32, 33, 63, 64, 65}) {
      std::vector<double> per(input.size() * k), out(input.size());
      forest.predict_per_tree(input, input.size(), 1, per, k);
      forest.predict(input, input.size(), 1, out, Accumulation::Fast, k);
      for (std::size_t r = 0; r < input.size(); ++r) {
        const auto value = leaves[r % 2];
        EXPECT_EQ(out[r], 5 + value * k * (k + 1));
        for (unsigned t = 0; t < k; ++t) {
          EXPECT_EQ(per[r * k + t], value * (fuse ? t + 1 : 1));
        }
      }
    }
  }
}

TEST(ObliviousVectorPrediction, IndependentCorrectionsAcrossBlocks) {
  const double big[] = {1e20, -1e20}, small[] = {1, -3}, bias[] = {2, 4};
  const ObliviousTree<double> trees[] = {
      {{}, big}, {{}, small, 2}, {{}, big, -1}};
  for (bool fuse : {false, true}) {
    const ObliviousForest<double> forest(trees, bias, 0.5, fuse);
    std::vector<double> out(130), per(390);
    forest.predict({}, 65, 0, out, Accumulation::Accurate);
    forest.predict_per_tree({}, 65, 0, per);
    for (unsigned r = 0; r < 65; ++r) {
      EXPECT_EQ(out[2 * r], 3);
      EXPECT_EQ(out[2 * r + 1], 1);
      EXPECT_EQ(per[6 * r + 3], fuse ? -6 : -3);
    }
  }
}

TEST(ObliviousVectorPrediction, DimensionsAndLimitsBeforeWrites) {
  const double bias[] = {1, 2};
  const ObliviousTree<float> trees[] = {{{}, bias}};
  EXPECT_THROW((ObliviousForest<float>(trees, {}, 1, true)),
               std::invalid_argument);
  EXPECT_THROW((ObliviousForest<float>(trees, 1)), std::invalid_argument);
  const std::array<ObliviousLevel<float>,
                   std::numeric_limits<std::size_t>::digits - 1>
      levels{};
  const ObliviousTree<float> overflow[] = {{levels, {}}};
  EXPECT_THROW((ObliviousForest<float>(overflow, bias, 1, true)),
               std::invalid_argument);
  const ObliviousForest<float> forest(trees, bias, 1, true);
  forest.predict({}, 0, 0, {});
  forest.predict_per_tree({}, 0, 0, {});
  std::array<double, 2> out{7, 8};
  EXPECT_THROW(forest.predict({}, 1, 0, out, Accumulation::Fast, 2),
               std::invalid_argument);
  EXPECT_THROW(forest.predict_per_tree({}, 1, 0, out, 2),
               std::invalid_argument);
  EXPECT_THROW(forest.predict_per_tree({}, 1, 0, out, 0),
               std::invalid_argument);
  EXPECT_THROW(forest.predict_per_tree({}, SIZE_MAX / 2 + 2, 0, out),
               std::invalid_argument);
  EXPECT_EQ(out, (std::array{7., 8.}));
  const ObliviousForest<float> empty({}, bias, 2, false);
  empty.predict({}, 1, 0, out);
  empty.predict_per_tree({}, 1, 0, {});
  EXPECT_TRUE(std::ranges::equal(out, bias));
}

}  // namespace
}  // namespace pixie::decision_tree
