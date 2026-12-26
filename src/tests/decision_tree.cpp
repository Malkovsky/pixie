#include <gtest/gtest.h>
#include <pixie/decision_tree/detail/bottom_up.h>
#include <pixie/decision_tree/detail/packed_bottom.h>
#include <pixie/decision_tree/detail/path_mask.h>
#include <pixie/decision_tree/detail/validate.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <random>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace pixie::decision_tree::detail {
namespace {

template <class T>
class ForestTest : public testing::Test {};
using Precisions = testing::Types<float, double>;
TYPED_TEST_SUITE(ForestTest, Precisions);

// Walk the original nodes and accumulate in source order without bins.
template <class T>
double SourceScore(const std::vector<std::vector<MixedSplit<T>>>& trees,
                   const std::vector<std::vector<double>>& values,
                   std::span<const T> row,
                   std::span<double> parts = {}) {
  double sum = 0;
  for (size_t t = 0; t < trees.size(); ++t) {
    int index = trees[t].empty() ? -1 : 0;
    while (index >= 0) {
      const auto& [s, categories] = trees[t][index];
      const T x = row[s.feature];
      bool left;
      if (std::isnan(x)) {
        left = categories.empty() ? !s.nan_right : s.category_nan_left;
      } else if (!categories.empty()) {
        left = std::ranges::find(categories, std::trunc(double(x))) !=
               categories.end();
      } else {
        left = s.strict ? x < s.threshold : x <= s.threshold;
      }
      index = left ? s.left : s.right;
    }
    if (!parts.empty()) {
      parts[t] = values[t][~index];
    }
    sum += values[t][~index];
  }
  return sum;
}

TEST(DecisionTreeScores, PathMaskSourceOverflow) {
  for (unsigned count : {31u, 32u, 33u, 65u}) {
    std::vector<std::vector<MixedSplit<double>>> trees(count);
    std::vector<std::vector<double>> values(count, {1.0, -1.0});
    std::vector<double> row(count);
    for (unsigned i = 0; i < count; ++i) {
      trees[i].push_back({{i, 0.0, -1, -2}, {0, 2, 3}});
    }
    const PathMaskForest<double> paths(trees, values);
    for (unsigned i = 0; i < count; ++i) {
      row[i] = 1.5;
      EXPECT_EQ(paths.evaluate(row), double(count) - 2 * (i + 1));
    }
  }
}

TEST(DecisionTreeScores, MixedShapesAndTails) {
  using Tree = std::vector<MixedSplit<double>>;
  for (unsigned last : {21u, 285u}) {
    std::vector<Tree> trees(32);
    std::vector<std::vector<double>> values(32);
    std::mt19937 rng(481);
    for (int t = 0; t < 32; ++t) {
      // Grow a tree by replacing a random leaf. Keep leaf IDs independent
      // of the DFS order and use non-integral scores to test reduction order.
      auto& tree = trees[t];
      tree.reserve(t);
      int32_t root = -1;
      std::vector<int32_t*> slots{&root};
      for (int i = 0; i < t; ++i) {
        int j = rng() % slots.size();
        auto& node = tree.emplace_back();
        node.split = {unsigned(i % 3), double(i % 5), *slots[j],
                      ~int32_t(i + 1), bool(i & 1),   bool(i & 2)};
        if (i % 3 == 0) {
          node.categories = {0, 3, last};
        }
        *slots[j] = i;
        slots[j] = &node.split.left;
        slots.push_back(&node.split.right);
        if (rng() & 1) {
          std::swap(node.split.left, node.split.right);
        }
      }
      for (int i = 0; i <= t; ++i) {
        values[t].push_back(double(rng()) / 1234567.0);
      }
    }
    const BottomUpForest<double> batch(trees, values);
    const PathMaskForest<double> paths(trees, values);
    const std::array<double, 15> domain{NAN,
                                        -INFINITY,
                                        INFINITY,
                                        -1,
                                        -0.75,
                                        0,
                                        1,
                                        2,
                                        3,
                                        3.5,
                                        4,
                                        std::nextafter(4., 5.),
                                        double(last),
                                        last + 0.9,
                                        65536};
    std::vector<double> rows, expected;
    for (size_t i = 0; i < 1025; ++i) {
      for (int j = 0; j < 3; ++j) {
        rows.push_back(domain[rng() % domain.size()]);
      }
      auto row = std::span(rows).last(3);
      expected.push_back(SourceScore<double>(trees, values, row));
      ASSERT_EQ(paths.evaluate(row), expected.back()) << i;
    }
    for (size_t n :
         {0, 1, 63, 64, 65, 127, 128, 255, 256, 257, 511, 512, 1025}) {
      std::vector<double> out(n, NAN);
      batch.evaluate(std::span(rows).first(n * 3), n, 3, out);
      ASSERT_TRUE(std::equal(out.begin(), out.end(), expected.begin())) << n;
    }
    EXPECT_THROW(batch.evaluate(rows, 1025, 2, expected),
                 std::invalid_argument);
    EXPECT_THROW(paths.evaluate({}), std::invalid_argument);
    values.back().pop_back();
    EXPECT_THROW((BottomUpForest<double>(trees, values)),
                 std::invalid_argument);
    EXPECT_THROW((PathMaskForest<double>(trees, values)),
                 std::invalid_argument);
  }
}

TYPED_TEST(ForestTest, WideBottomDomains) {
  using T = TypeParam;
  // ID 511 fills the last bitmap bit even before reserving a NaN bin.
  std::vector<std::vector<MixedSplit<T>>> trees{
      {{{1, 0, -1, 1, false, false, true}, {0, 511}},
       {{0, 511, -2, -3, true}, {}}},
      {{{2, 0, -1, -2, false, false, true}, {0, 0xffffff00u, UINT32_MAX}}},
      {{{2, 0, -1, -2}, {65537, UINT32_MAX}}}};
  std::vector<std::vector<double>> values{{1, 2, 3}, {4, 8}, {16, 32}};
  for (unsigned i = 1; i <= 513; ++i) {
    trees[1][0].categories.push_back(2 * i);
    trees.push_back({{{0, T(i), -1, -2, false, bool(i & 1)}, {}}});
    values.push_back({64. * i, 0});
  }

  const T cuts[] = {NAN,     -INFINITY,
                    0,       1,
                    510,     std::nextafter(T(511), T(0)),
                    511,     std::nextafter(T(511), T(512)),
                    512,     513,
                    INFINITY};
  const T ids[] = {
      NAN,           -INFINITY, -1,      -0.5, 0,       510,
      511.75,        512,       1026.5,  1027, 65537.5, T(0xffffff00u),
      T(UINT32_MAX), T{0x1p32}, INFINITY};
  constexpr size_t n = 259;
  std::vector<T> rows;
  for (size_t i = 0; i < n; ++i) {
    rows.insert(rows.end(), {cuts[i % std::size(cuts)], ids[i % std::size(ids)],
                             ids[(i + 3) % std::size(ids)]});
  }
  for (bool linked : {false, true}) {
    SCOPED_TRACE(linked);
    if (linked) {
      auto& spine = trees.emplace_back();
      auto& scores = values.emplace_back();
      for (int i = 0; i < 32; ++i) {
        spine.push_back({{0, T(i), ~i, i + 1, false, true}, {}});
        scores.push_back(i);
      }
      spine.push_back(trees[1][0]);
      spine.back().split.left = ~32;
      spine.back().split.right = ~33;
      scores.insert(scores.end(), {32, 33});
    }
    const PackedBottomForest<T> packed(trees, values);
    const auto [exported, payloads] = packed.export_model();
    ASSERT_EQ(exported.size(), trees.size());
    ASSERT_EQ(payloads.size(), trees.size());
    std::vector<double> out(n, NAN), range(n, NAN), dense(n, NAN);
    packed.evaluate(rows, n, 3, out);
    packed.evaluate_range(rows, n, 3, range, 1, trees.size());
    if (!linked) {
      BottomUpForest<T>(trees, values).evaluate(rows, n, 3, dense);
    }
    std::vector<double> actual(trees.size()), expected(trees.size());
    for (size_t i = 0; i < n; ++i) {
      SCOPED_TRACE(i);
      const auto row = std::span(rows).subspan(3 * i, 3);
      const double sum = SourceScore<T>(trees, values, row, expected);
      ASSERT_EQ(SourceScore<T>(exported, payloads, row, actual), sum);
      ASSERT_EQ(actual, expected);
      std::ranges::fill(actual, NAN);
      packed.contributions(row, actual);
      ASSERT_EQ(actual, expected);
      ASSERT_EQ(out[i], sum);
      ASSERT_EQ(range[i], sum - expected[0]);
      if (!linked) {
        ASSERT_EQ(dense[i], sum);
      }
    }
  }
}

TEST(DecisionTreeScores, RepresentationLimits) {
  std::vector<std::vector<MixedSplit<double>>> trees(1);
  std::vector<std::vector<double>> values;
  EXPECT_THROW(PathMaskForest<double>(trees, values), std::invalid_argument);
  EXPECT_THROW(BottomUpForest<double>(trees, values), std::invalid_argument);
  EXPECT_THROW(PackedBottomForest<double>(trees, values),
               std::invalid_argument);

  values = {{1, 2}};
  trees.front().push_back({{UINT32_MAX, 0, -1, -2}, {}});
  EXPECT_THROW(PathMaskForest<double>(trees, values), std::invalid_argument);
  EXPECT_THROW(BottomUpForest<double>(trees, values), std::invalid_argument);
  trees.front().front().split.feature = 0;
  EXPECT_THROW(PathMaskForest<double>(trees, values, 0), std::length_error);
}

TYPED_TEST(ForestTest, BottomUpColumnLimit) {
  using T = TypeParam;
  constexpr unsigned width = 128, count = 65;
  std::vector<std::vector<MixedSplit<T>>> trees(width);
  std::vector<std::vector<double>> values(width, {0, 1});
  for (unsigned i = 0; i < width; ++i) {
    trees[i].push_back({{i, 0, -1, -2}, {}});
  }
  trees[127][0].split.nan_right = true;
  std::vector<T> rows(count * width);
  for (unsigned i = 0; i < count; ++i) {
    rows[i * width] = T(510 + i % 5);
    rows[i * width + 126] = i == 0 ? NAN : T((i * 7) % 37);
    rows[i * width + 127] = i % 2 ? -1 : NAN;
  }

  // Force hierarchical encoding without changing the last two column IDs.
  for (unsigned categories : {0, 513}) {
    for (unsigned id = 0; id < categories; ++id) {
      trees[0][0].categories.push_back(id);
    }
    SCOPED_TRACE(categories);
    const PackedBottomForest<T> packed(trees, values);
    const auto [model, payloads] = packed.export_model();
    std::vector<double> dense(count), out(count), parts(width);
    BottomUpForest<T>(trees, values).evaluate(rows, count, width, dense);
    packed.evaluate(rows, count, width, out);
    packed.contributions(std::span(rows).first(width), parts);
    EXPECT_EQ(parts[126], 0);
    EXPECT_EQ(parts[127], 1);
    for (unsigned i = 0; i < count; ++i) {
      auto row = std::span(rows).subspan(i * width, width);
      const auto expected = SourceScore<T>(trees, values, row);
      EXPECT_EQ(dense[i], expected);
      EXPECT_EQ(out[i], expected);
      EXPECT_EQ(SourceScore<T>(model, payloads, row), expected);
    }

    auto check_batches = [&](const PackedBottomForest<T>& forest) {
      SCOPED_TRACE(trees.size());
      for (size_t n : {15, 16, 17, 31, 32, 33}) {
        std::vector<double> result(n, NAN);
        forest.evaluate(std::span(rows).first(n * width), n, width, result);
        for (size_t i = 0; i < n; ++i) {
          const auto row = std::span(rows).subspan(i * width, width);
          ASSERT_EQ(result[i], SourceScore<T>(trees, values, row))
              << "n=" << n << " row=" << i;
        }
      }
    };
    check_batches(packed);

    // A full tile routes only some lanes to the final column in a partial tile.
    auto& spine = trees.emplace_back();
    auto& scores = values.emplace_back();
    for (int i = 0; i < 31; ++i) {
      spine.push_back({{126, T(i), ~i, i + 1}, {}});
      scores.push_back(2 * i);
    }
    spine.push_back({{127, 0, ~31, ~32, false, true}, {}});
    scores.insert(scores.end(), {62, 64});
    check_batches(PackedBottomForest<T>(trees, values));
    trees.pop_back();
    values.pop_back();
  }

  // Numeric source 0 is distinct from categorical source 0.
  trees.push_back({{{0, 0, -1, -2}, {}}});
  values.push_back({0, 1});
  EXPECT_THROW(BottomUpForest<T>(trees, values), std::length_error);
  EXPECT_THROW(PackedBottomForest<T>(trees, values), std::length_error);
}

TYPED_TEST(ForestTest, PackedRangesAndDimensionErrors) {
  using T = TypeParam;
  const NumericSplit<T> invalid[] = {{UINT32_MAX, 0, -1, -2}};
  EXPECT_THROW(Validate<T>(invalid), std::invalid_argument);
  std::vector<std::vector<MixedSplit<T>>> trees(8);
  std::vector<std::vector<double>> values(8, {2});
  const T row[] = {1};
  double out[1];
  for (int count : {1, 32}) {
    auto& tree = trees.back();
    tree.clear();
    for (int i = 0; i < count; ++i) {
      tree.push_back({{0, 0, ~i, i + 1 == count ? ~count : i + 1}, {}});
    }
    values.back().assign(count + 1, 3);
    PackedBottomForest<T> packed(trees, values);
    packed.index_short_batches();
    packed.index_short_batches();
    packed.evaluate_range(row, 1, 1, out, 3, 3);
    EXPECT_EQ(out[0], 0);
    packed.evaluate_range(row, 1, 1, out, 0, 7);
    EXPECT_EQ(out[0], 14);
    packed.evaluate_range(row, 1, 1, out, 1, 8);
    EXPECT_EQ(out[0], 15);
    EXPECT_THROW(packed.evaluate_range(row, 1, 1, out, 2, 1),
                 std::invalid_argument);
    EXPECT_THROW(packed.evaluate_range(row, 1, 1, out, 0, 9),
                 std::invalid_argument);
    packed.contributions(row, out);
    EXPECT_EQ(out[0], 2);
    double too_many[9];
    EXPECT_THROW(packed.contributions(row, too_many), std::invalid_argument);
    EXPECT_THROW(packed.contributions({}, out), std::invalid_argument);
    EXPECT_THROW(packed.evaluate({}, 1, 0, out), std::invalid_argument);
    EXPECT_THROW(packed.evaluate({}, 1, 1, out), std::invalid_argument);
    EXPECT_THROW(packed.evaluate(row, 1, 1, {}), std::invalid_argument);
    EXPECT_THROW(packed.evaluate(row, 0, 1, {}), std::invalid_argument);
  }
}

TYPED_TEST(ForestTest, PackedMixedTilesAndTails) {
  using T = TypeParam;
  // Combining the constants before scoring the intervening tree changes the
  // sum.
  std::vector<std::vector<MixedSplit<T>>> trees{
      {}, {{{0, 0, -1, -2}, {}}}, {}, {}};
  std::vector<std::vector<double>> values{{1e20}, {1, 2}, {-1e20}, {}};
  for (int i = 0; i < 32; ++i) {
    trees.back().push_back({{0, T(i), ~i, i == 31 ? ~32 : i + 1}, {}});
    values.back().push_back(i + 1);
  }
  values.back().push_back(33);
  EXPECT_THROW(BottomUpForest<T>(trees, values), std::length_error);
  if constexpr (std::is_same_v<T, double>) {
    EXPECT_THROW(PathMaskForest<double>(trees, values), std::length_error);
  }

  std::mt19937 rng(481);
  for (int leaves : {31, 255, 1, 32, 64}) {
    auto& tree = trees.emplace_back();
    // Heap order, with leaf IDs reversed relative to their heap positions.
    auto child = [leaves](int i) {
      return i < leaves - 1 ? i : ~(2 * leaves - 2 - i);
    };
    for (int i = 0; i < leaves - 1; ++i) {
      const unsigned level = std::bit_width(unsigned(i + 1)) - 1;
      auto& node = tree.emplace_back();
      node.split = {level,       0,          child(2 * i + 1), child(2 * i + 2),
                    bool(i & 1), bool(i & 2)};
      if (level % 2) {
        node.categories = {0, unsigned(i + 1), 511};
      }
    }
    for (double& value : values.emplace_back(leaves)) {
      value = double(rng()) / 1234567.0 - 1700;
    }
  }

  // Eight independent decisions reach every leaf before probing ties and NaNs.
  constexpr size_t width = 8;
  const T probes[] = {NAN, 0, -0.5, 7.75, 510, 511, -INFINITY, INFINITY};
  std::vector<T> rows;
  std::vector<double> expected;
  for (size_t i = 0; i < 513; ++i) {
    for (size_t level = 0; level < width; ++level) {
      const bool right = (i >> level) & 1;
      rows.push_back(i >= 256    ? probes[rng() % width]
                     : level % 2 ? T(right ? 510 : 511)
                     : right     ? T(1 + i / 2)
                                 : T(-1));
    }
    expected.push_back(
        SourceScore<T>(trees, values, std::span(rows).last(width)));
  }
  const PackedBottomForest<T> batch(trees, values);
  const auto [exported, payloads] = batch.export_model();
  const PackedBottomForest<T> restored(exported, payloads);
  std::vector<double> scores(expected.size(), NAN);
  restored.evaluate(rows, scores.size(), width, scores);
  EXPECT_EQ(scores, expected);

  const auto row = std::span(rows).first(width);
  std::array<double, 1> result{1};
  batch.evaluate_range(row, 1, width, result, 2, 2);
  EXPECT_EQ(result[0], 0);
  EXPECT_THROW(batch.evaluate_range(row, 1, width, result, 2, 1),
               std::invalid_argument);
  EXPECT_THROW(batch.evaluate(row, 2, width, result), std::invalid_argument);
  batch.contributions(row, result);
  EXPECT_EQ(result[0], 1e20);
  values.back().pop_back();
  EXPECT_THROW(PackedBottomForest<T>(trees, values), std::invalid_argument);
  for (size_t n :
       {0, 1, 31, 32, 33, 63, 64, 65, 255, 256, 257, 511, 512, 513}) {
    std::vector<double> out(n, NAN);
    batch.evaluate(std::span(rows).first(n * width), n, width, out);
    for (size_t i = 0; i < n; ++i) {
      ASSERT_EQ(out[i], expected[i]) << "n=" << n << " row=" << i;
    }
  }
}

template <class T>
void CheckBottomUpBatches(const std::vector<std::vector<MixedSplit<T>>>& trees,
                          const std::vector<std::vector<double>>& values,
                          const std::vector<T>& domain) {
  const BottomUpForest<T> forest(trees, values);
  alignas(32) std::array<T, 770> storage;
  auto rows = std::span(storage).subspan(1);
  std::vector<double> expected;
  for (size_t i = 0; i < rows.size(); ++i) {
    rows[i] = domain[i % domain.size()];
    expected.push_back(SourceScore<T>(trees, values, rows.subspan(i, 1)));
  }
  for (size_t n : {15, 16, 17, 31, 32, 33, 63, 64, 65, 127, 128, 129, 255, 256,
                   257, 769}) {
    std::vector<double> out(n, NAN);
    forest.evaluate(rows.first(n), n, 1, out);
    for (size_t i = 0; i < n; ++i) {
      ASSERT_EQ(out[i], expected[i])
          << "n=" << n << " row=" << i << " x=" << rows[i];
    }
  }
}

TYPED_TEST(ForestTest, BottomUpBitmapExtents) {
  using T = TypeParam;
  for (unsigned extent :
       {31, 32, 33, 127, 128, 129, 255, 256, 257, 383, 384, 385, 511, 512}) {
    SCOPED_TRACE(extent);
    const T last = T(extent - 1);
    const std::vector<std::vector<MixedSplit<T>>> trees{
        {{{0, 0, -1, -2}, {0, 7, extent - 1}}}};
    const std::vector<std::vector<double>> values{{1, -1}};
    const std::vector<T> domain{last,      last - 1, last + T(0.75),
                                T(extent), -1,       -0.75,
                                0,         1,        7.5,
                                8,         31,       32,
                                127,       128,      255,
                                256,       383,      384,
                                511,       512,      NAN,
                                -INFINITY, INFINITY};
    CheckBottomUpBatches(trees, values, domain);
  }
}

TYPED_TEST(ForestTest, BottomUpNumericalCuts) {
  using T = TypeParam;
  // Each column needs two extra ranks for the final interval and NaN.
  for (int cuts :
       {7, 8, 9, 15, 16, 17, 29, 30, 31, 32, 33, 126, 254, 382, 510}) {
    SCOPED_TRACE(cuts);
    std::vector<std::vector<MixedSplit<T>>> trees;
    std::vector<std::vector<double>> values;
    std::vector<T> domain{NAN, -INFINITY, INFINITY};
    for (int i = 0; i < cuts; ++i) {
      const T threshold = T(1 + i / 2);
      trees.push_back({{{0, threshold, -1, -2, bool(i & 1), bool(i & 2)}, {}}});
      values.push_back({double(i + 1), 0});
      if (i % 2 == 0) {
        domain.push_back(threshold);
        domain.push_back(std::nextafter(threshold, T(0)));
        domain.push_back(std::nextafter(threshold, T(INFINITY)));
      }
    }
    CheckBottomUpBatches(trees, values, domain);
  }
}

TYPED_TEST(ForestTest, DeepInterleavedAndNarrowContinuations) {
  using T = TypeParam;
  // Narrow (<32 bins) three-tile spine: one sample per 16-row cohort walks
  // through two continuation tiles while peers exit in the root tile.
  {
    std::vector<std::vector<MixedSplit<T>>> trees(2);
    std::vector<std::vector<double>> values(2);
    for (int i = 0; i < 65; ++i) {
      trees[0].push_back(
          {{0, T(i % 16), ~i, i == 64 ? ~65 : i + 1, false, bool(i & 1)}, {}});
      values[0].push_back(i + 0.5);
    }
    values[0].push_back(65.5);
    trees[1].push_back({{0, T(4), -1, -2}, {}});
    values[1] = {10.0, 20.0};

    constexpr std::size_t count = 83;
    std::vector<T> rows(count);
    for (std::size_t i = 0; i < count; ++i) {
      rows[i] = i % 16 == 5   ? T(100)
                : i % 16 == 9 ? std::numeric_limits<T>::quiet_NaN()
                              : T(-1);
    }
    const PackedBottomForest<T> packed(trees, values);
    std::vector<double> out(count, NAN);
    packed.evaluate(rows, count, 1, out);
    for (std::size_t i = 0; i < count; ++i) {
      ASSERT_EQ(out[i], SourceScore<T>(trees, values, {&rows[i], 1})) << i;
    }
  }

  // Eight deep numerical trees (>=128 splits/tree) with short-batch index:
  // column 0 uses HybridSearch (<=254 cuts); column 1 exceeds 254 cuts.
  {
    std::vector<std::vector<MixedSplit<T>>> trees(8);
    std::vector<std::vector<double>> values(8);
    for (int t = 0; t < 8; ++t) {
      for (int i = 0; i < 130; ++i) {
        const unsigned col = (i + t) % 2;
        const T cut = col == 0 ? T(i % 24) : T(t * 32 + (i % 32));
        trees[t].push_back(
            {{col, cut, ~i, i == 129 ? ~130 : i + 1, bool(i & 1), bool(t & 1)},
             {}});
        values[t].push_back(0.25 * (t + 1) * (i + 1));
      }
      values[t].push_back(-3.5 * (t + 1));
    }
    PackedBottomForest<T> packed(trees, values);
    packed.index_short_batches();
    constexpr std::size_t count = 85;
    std::vector<T> rows(count * 2);
    for (std::size_t i = 0; i < count; ++i) {
      rows[2 * i] = i % 17 == 0 ? std::numeric_limits<T>::quiet_NaN()
                                : T(int(i % 30) - 2);
      rows[2 * i + 1] =
          i % 19 == 0 ? std::numeric_limits<T>::quiet_NaN() : T((i * 11) % 260);
    }
    for (std::size_t n : {7, 20, 85}) {
      std::vector<double> out(n, NAN);
      packed.evaluate(std::span(rows).first(2 * n), n, 2, out);
      for (std::size_t i = 0; i < n; ++i) {
        const auto row = std::span(rows).subspan(2 * i, 2);
        ASSERT_EQ(out[i], SourceScore<T>(trees, values, row))
            << "n=" << n << " row=" << i;
      }
    }
  }
}

}  // namespace
}  // namespace pixie::decision_tree::detail
