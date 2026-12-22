#include <gtest/gtest.h>
#include <pixie/decision_tree/batch.h>
#include <pixie/decision_tree/binned.h>
#include <pixie/decision_tree/bottom_up.h>
#include <pixie/decision_tree/categorical.h>
#include <pixie/decision_tree/cohort.h>
#include <pixie/decision_tree/engine.h>
#include <pixie/decision_tree/horizontal.h>
#include <pixie/decision_tree/interleaved.h>
#include <pixie/decision_tree/irregular.h>
#include <pixie/decision_tree/packed.h>
#include <pixie/decision_tree/packed_bottom.h>
#include <pixie/decision_tree/packed_path.h>
#include <pixie/decision_tree/path_mask.h>
#include <pixie/decision_tree/scalar.h>
#include <pixie/decision_tree/tiled.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace pixie::decision_tree {
namespace {

TEST(DecisionTreeScores, PathMaskSourceOverflow) {
  for (unsigned count : {31u, 32u, 33u, 65u}) {
    std::vector<std::vector<MixedSplit<double>>> trees(count);
    std::vector<std::vector<double>> values(count, {1.0, -1.0});
    std::vector<double> row(count);
    for (unsigned i = 0; i < count; ++i) {
      trees[i].push_back({{i, 0.0, -1, -2}, {0, 2, 3}});
    }
    const PathMaskForest paths(trees, values);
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
    const PathMaskForest paths(trees, values);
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
      double sum = 0;
      for (size_t t = 0; t < trees.size(); ++t) {
        int index = trees[t].empty() ? -1 : 0;
        while (index >= 0) {
          const auto& [s, categories] = trees[t][index];
          double x = row[s.feature];
          bool left = categories.empty()
                          ? (std::isnan(x) ? !s.nan_right
                             : s.strict    ? x < s.threshold
                                           : x <= s.threshold)
                          : (std::trunc(x) == 0 || std::trunc(x) == 3 ||
                             std::trunc(x) == last);
          index = left ? s.left : s.right;
        }
        sum += values[t][~index];
      }
      expected.push_back(sum);
      ASSERT_EQ(paths.evaluate(row), sum);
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
    EXPECT_THROW((PathMaskForest(trees, values)), std::invalid_argument);
  }
}

template <class T, unsigned Bits>
void CheckMixed() {
  std::vector<std::vector<MixedSplit<T>>> trees(70);
  for (unsigned i = 0; i < 69; ++i) {
    trees[i] = {{{0, 0, 1, -1}, {0, i + 1, 257}},
                {{1, T(2), -2, 2, true, true}, {}},
                {{2, 0, -3, -4}, {i, 500}}};
  }
  CategoricalForest<T, Bits> forest(trees);
  std::array<uint32_t, 70> out;
  for (int j = -1; j < 502; ++j) {
    std::array<T, 3> row{T(j), T(2), T(j - 1)};
    forest.template evaluate<8>(row, out);
    for (int i = 0; i < 69; ++i) {
      bool left = j == 0 || j == i + 1 || j == 257;
      ASSERT_EQ(out[i], !left ? 0u : j - 1 == i ? 2u : 3u);
    }
    ASSERT_EQ(out.back(), 0u);
  }
  for (T x : {T(NAN), T(INFINITY), T(65536), T(-1)}) {
    std::array<T, 3> row{x, 0, 0};
    forest.evaluate(row, out);
    EXPECT_EQ(out[0], 0u);
    row = {T(257), T(NAN), x};
    forest.evaluate(row, out);
    EXPECT_EQ(out[0], 3u);
    row = {T(257), T(1), x};
    forest.evaluate(row, out);
    EXPECT_EQ(out[0], 1u);
  }
  EXPECT_THROW(forest.evaluate({}, out), std::invalid_argument);
}

TEST(DecisionTreeMixed, Membership) {
  CheckMixed<float, 0>();
  CheckMixed<double, 0>();
  CheckMixed<float, 24>();
  CheckMixed<double, 56>();
  CheckMixed<float, 32>();
  CheckMixed<double, 64>();
}

TEST(DecisionTreeMixed, Budget) {
  std::vector<std::vector<uint32_t>> sets{{0, 1}, {0, 2}, {0, 3}};
  EXPECT_THROW(CategoryPlan(sets, 1, 4), std::length_error);
  EXPECT_THROW(CategoryPlan(sets, 2, 1), std::runtime_error);
  CategoryPlan plan(sets, 2, 3);
  EXPECT_GE(plan.count, 2u);
  for (unsigned i = 0; i < sets.size(); ++i) {
    for (unsigned c = 0; c < 4; ++c) {
      unsigned j = plan.translations[c * plan.count + plan.permutation[i]] -
                   plan.base[i];
      EXPECT_EQ(j < 2 && ((plan.bitmap[i] >> j) & 1), c == 0 || c == i + 1);
    }
  }
}

TEST(DecisionTreeMixed, FullWordAndUnknown) {
  std::vector<std::vector<MixedSplit<double>>> trees(1);
  std::vector<uint32_t> ids;
  for (unsigned i = 0; i < 64; ++i) {
    ids.push_back(i);
  }
  trees[0].push_back({{0, 0, -1, -2}, ids});
  CategoricalForest<double, 64> zero(trees);
  CategoricalForest<double, 0> answers(trees);
  for (unsigned i = 0; i <= 64; ++i) {
    const std::array<double, 1> row{double(i)};
    std::array<uint32_t, 1> out;
    zero.evaluate(row, out);
    EXPECT_EQ(out[0], i == 64);
    answers.evaluate(row, out);
    EXPECT_EQ(out[0], i == 64);
  }
}

template <unsigned Depth>
void check_decode() {
  constexpr unsigned splits = (1u << Depth) - 1;
  for (unsigned decisions = 0; decisions < (1u << splits); ++decisions) {
    unsigned node = 0;
    while (node < splits) {
      node = 2 * node + 1 + ((decisions >> node) & 1u);
    }
    ASSERT_EQ(detail::decode<Depth>(decisions), 1u << (node - splits))
        << "decisions=" << decisions;
  }
}

TEST(DecisionTreeDecode, AllCompleteTiles) {
  check_decode<3>();
  check_decode<4>();
}

template <class Tree>
class DecisionTreeTest : public testing::Test {};

template <class... Other>
using WithIrregularTrees =
    testing::Types<Other...,
                   IrregularTree<float, 7>,
                   IrregularTree<double, 7>,
                   IrregularTree<float, 15>,
                   IrregularTree<double, 15>,
                   IrregularTree<float, 7, true>,
                   IrregularTree<double, 7, true>,
                   IrregularTree<float, 15, true>,
                   IrregularTree<double, 15, true>,
                   IrregularTree<float, 7, false, true>,
                   IrregularTree<double, 7, false, true>>;

using Trees = WithIrregularTrees<ScalarTree<float>,
                                 PackedTree<float>,
                                 PackedTree<double>,
                                 ScalarTree<double>,
                                 TiledTree<float, 96>,
                                 TiledTree<double, 96>,
                                 TiledTree<float, 128>,
                                 TiledTree<double, 128>,
                                 TiledTree<double, 160>,
                                 TiledTree<float, 128, uint16_t>,
                                 TiledTree<double, 128, uint16_t>>;
TYPED_TEST_SUITE(DecisionTreeTest, Trees);

TYPED_TEST(DecisionTreeTest, Constant) {
  using T = typename TypeParam::value_type;
  uint32_t ids[] = {42};
  const TypeParam tree(std::span<const NumericSplit<T>>{}, ids);
  EXPECT_EQ(tree.leaf_count(), 1u);
  EXPECT_EQ(tree.evaluate({}), 0u);
  EXPECT_EQ(ids[0], 0u);
}

TYPED_TEST(DecisionTreeTest, EqualityAndNanRoutingAreIndependent) {
  using T = typename TypeParam::value_type;
  const T inf = std::numeric_limits<T>::infinity();
  for (bool strict : {false, true}) {
    for (bool nan_right : {false, true}) {
      const NumericSplit<T> splits[] = {{0, 0, ~1, ~0, strict, nan_right}};
      uint32_t ids[] = {2, 2};
      const TypeParam tree(splits, ids);
      for (T x :
           {-inf, -T{0}, T{0}, inf, std::numeric_limits<T>::quiet_NaN()}) {
        const T row[] = {x};
        const auto id = tree.evaluate(row);
        ASSERT_LT(id, 2u);
        const bool right =
            std::isnan(x) ? nan_right : x > 0 || (strict && x == 0);
        EXPECT_EQ(ids[id], right ? 0u : 1u)
            << "x=" << x << " strict=" << strict << " nan_right=" << nan_right;
      }
    }
  }
}

TYPED_TEST(DecisionTreeTest, RowTailsAndWideGather) {
  using T = typename TypeParam::value_type;
  for (unsigned width : {1u, 4u, 7u, 8u, 9u, 13u, 15u, 16u, 17u, 23u, 24u, 25u,
                         31u, 32u, 33u, 64u, 256u}) {
    std::vector<T> row(width, T{-1});
    for (unsigned i = 0; i < width; ++i) {
      const NumericSplit<T> splits[] = {{i, 0, ~0, ~1}};
      std::array<uint32_t, 2> ids{UINT32_MAX, UINT32_MAX};
      const TypeParam tree(splits, ids);
      row[i] = 1;
      ASSERT_EQ(ids.at(tree.evaluate(row)), 1u) << width << ':' << i;
      row[i] = -1;
      ASSERT_EQ(ids.at(tree.evaluate(row)), 0u);
    }
  }
}

TYPED_TEST(DecisionTreeTest, RandomIrregularTreesMatchSplitWalk) {
  using T = typename TypeParam::value_type;
  std::mt19937 rng(42);
  std::uniform_int_distribution<int> sample(-3, 3);
  for (int32_t n : {2, 7, 8, 15, 16, 31, 64, 127, 257}) {
    if constexpr (std::is_same_v<TypeParam, PackedTree<float>>) {
      if (n > 255) {
        continue;
      }
    }
    SCOPED_TRACE(n);
    std::vector<NumericSplit<T>> splits(n);
    int32_t root = 0;
    std::vector<int32_t*> open{&root};
    for (int32_t i = 0; i < n; ++i) {
      // Expand a random open edge, then number the remaining leaves at random.
      auto& edge = open[rng() % open.size()];
      *edge = i;
      auto& s = splits[i];
      s = {uint32_t(rng() % 16), T(sample(rng)), 0, 0,
           bool(rng() & 1),      bool(rng() & 1)};
      edge = &s.left;
      open.push_back(&s.right);
    }
    std::shuffle(open.begin(), open.end(), rng);
    for (int32_t i = 0; i <= n; ++i) {
      *open[i] = ~i;
    }

    std::vector<uint32_t> ids(open.size(), ~0u);
    const TypeParam tree(splits, ids);
    EXPECT_EQ(tree.leaf_count(), ids.size());
    EXPECT_GT(tree.size_bytes(), 0u);
    auto sorted = ids;
    std::sort(sorted.begin(), sorted.end());
    for (uint32_t i = 0; i < sorted.size(); ++i) {
      ASSERT_EQ(sorted[i], i);
    }

    for (int trial = 0; trial < 256; ++trial) {
      std::array<T, 16> row;
      for (auto& x : row) {
        x = rng() % 8 ? T(sample(rng)) : std::numeric_limits<T>::quiet_NaN();
      }
      int32_t node = root;
      while (node >= 0) {
        const auto& s = splits[node];
        const T x = row[s.feature];
        const bool left = std::isnan(x) ? !s.nan_right
                          : s.strict    ? x < s.threshold
                                        : x <= s.threshold;
        node = left ? s.left : s.right;
      }
      const auto id = tree.evaluate(row);
      ASSERT_LT(id, ids.size());
      ASSERT_EQ(ids[id], uint32_t(~node)) << "trial=" << trial;
    }
  }
}

TYPED_TEST(DecisionTreeTest, RejectsInvalidTreesAndSpanSizes) {
  using T = typename TypeParam::value_type;
  auto reject = [](std::vector<NumericSplit<T>> splits) {
    EXPECT_THROW((void)TypeParam(splits), std::invalid_argument);
  };
  reject({{0, 0, 0, ~0}});                  // Cycle.
  reject({{0, 0, 1, ~0}});                  // Missing split.
  reject({{0, 0, ~0, ~2}});                 // Missing leaf.
  reject({{0, 0, ~0, ~0}});                 // Duplicate leaf.
  reject({{0, 0, 1, 1}, {0, 0, ~0, ~1}});   // Shared split.
  reject({{0, 0, ~0, ~1}, {0, 0, 1, ~2}});  // Unreachable cycle.

  reject({{0, std::numeric_limits<T>::quiet_NaN(), ~0, ~1}});
  const NumericSplit<T> splits[] = {{2, 0, ~0, ~1}};
  uint32_t ids[3] = {};
  EXPECT_THROW((void)TypeParam(splits, ids), std::invalid_argument);
  EXPECT_THROW((void)TypeParam(splits, std::span(ids).first(1)),
               std::invalid_argument);
  const TypeParam tree(splits);
  const T row[] = {0, 0};
  EXPECT_THROW((void)tree.evaluate(row), std::invalid_argument);
}

template <class Tree>
class IrregularTreeTest;

template <class T, unsigned K, bool Expanded, bool Shared>
class IrregularTreeTest<IrregularTree<T, K, Expanded, Shared>>
    : public testing::Test {
 protected:
  static constexpr unsigned capacity = K;
};

using IrregularTrees = WithIrregularTrees<>;
TYPED_TEST_SUITE(IrregularTreeTest, IrregularTrees);

TYPED_TEST(IrregularTreeTest, PackedAnswers) {
  using T = typename TypeParam::value_type;
  using Word = std::conditional_t<sizeof(T) == 4, uint32_t, uint64_t>;
  const Word predicate =
      std::bit_cast<Word>(std::numeric_limits<T>::quiet_NaN());
  const NumericSplit<T> splits[] = {
      {0, std::bit_cast<T>(predicate), 1, -3, true, true},
      {1, 1, -1, -2, true}};
  const uint8_t categorical[] = {1, 0};
  std::array<uint32_t, 3> ids{};
  const TypeParam tree(splits, ids, {}, categorical);
  for (unsigned i = 0; i < std::numeric_limits<Word>::digits; ++i) {
    const Word answer = Word{1} << i;
    const T row[] = {std::bit_cast<T>(answer), T(i % 2)};
    EXPECT_EQ(ids.at(tree.evaluate(row)), (predicate & answer) ? i % 2 : 2u)
        << i;
  }
}

TYPED_TEST(IrregularTreeTest, MixedSpineAtRowBoundaries) {
  using T = typename TypeParam::value_type;
  using Word = std::conditional_t<sizeof(T) == 4, uint32_t, uint64_t>;
  constexpr int n = TestFixture::capacity + 2;
  constexpr Word sign = Word{1} << (std::numeric_limits<Word>::digits - 1);
  for (unsigned width : {17u, 23u, 24u, 25u, 31u, 32u, 33u, 256u}) {
    SCOPED_TRACE(width);
    std::array<NumericSplit<T>, n> splits;
    std::array<uint8_t, n> categorical;
    std::vector<T> row(width);
    // A right spine puts the last split of the full tile in lane K-1.
    // Use the last feature there and put an arbitrary bitmap in feature zero.
    for (int i = 0; i < n; ++i) {
      const unsigned feature = i == n - 3 ? width - 1 : i == n - 1 ? n - 3 : i;
      categorical[i] = i % 2 == 0;
      const Word mask = i % 4 ? sign : Word{1};
      splits[i] = {feature, categorical[i] ? std::bit_cast<T>(mask) : T(0),
                   ~i,      i + 1 == n ? ~n : i + 1,
                   true,    true};
      row[feature] = categorical[i] ? std::bit_cast<T>(Word(~mask))
                     : i % 4 == 1   ? T(0)
                                    : std::numeric_limits<T>::quiet_NaN();
    }
    std::array<uint32_t, n + 1> ids{};
    const TypeParam tree(splits, ids, {}, categorical);
    ASSERT_EQ(tree.tile_count(), 2u);
    for (int i = n; i >= 0; --i) {
      if (i < n) {
        row[splits[i].feature] = categorical[i] ? splits[i].threshold : T(-1);
      }
      ASSERT_EQ(ids.at(tree.evaluate(row)), unsigned(i));
      ASSERT_EQ(tree.visits(row), i < n - 2 ? 1u : 2u) << i;
    }
  }
}

TYPED_TEST(IrregularTreeTest, EverySmallShapeAndDecisionMask) {
  using T = typename TypeParam::value_type;
  constexpr unsigned catalan[] = {1, 1, 2, 5, 14, 42, 132, 429};
  for (unsigned n = 0; n <= 7; ++n) {
    unsigned count = 0;
    // Preorder: one opens two children, zero is a leaf. Omit the final leaf.
    for (unsigned shape = 0; shape < (1u << (2 * n)); ++shape) {
      int slots = 1;
      for (unsigned i = 0; slots && i < 2 * n; ++i) {
        slots += (shape >> i) & 1 ? 1 : -1;
      }
      if (slots != 1) {
        continue;
      }
      ++count;
      SCOPED_TRACE(shape);
      std::vector<NumericSplit<T>> splits(n);
      unsigned pos = 0, next = 0;
      int32_t leaf = n;
      auto parse = [&](auto& self) -> int32_t {
        if (!((shape >> pos++) & 1)) {
          return ~leaf--;
        }
        const unsigned i = next++;
        splits[i] = {i, 0, self(self), self(self)};
        return i;
      };
      const int32_t root = parse(parse);
      std::vector<uint32_t> ids(n + 1, UINT32_MAX);
      const TypeParam tree(splits, ids);
      ASSERT_EQ(tree.tile_count(), n ? 1u : 0u);
      std::vector<T> row(n);
      for (unsigned mask = 0; mask < (1u << n); ++mask) {
        for (unsigned i = 0; i < n; ++i) {
          row[i] = T((mask >> i) & 1);
        }
        int32_t node = root;
        while (node >= 0) {
          node = (mask >> node) & 1 ? splits[node].right : splits[node].left;
        }
        ASSERT_EQ(ids.at(tree.evaluate(row)), uint32_t(~node)) << mask;
        ASSERT_EQ(tree.visits(row), tree.tile_count()) << mask;
      }
    }
    EXPECT_EQ(count, catalan[n]);
  }
}

TYPED_TEST(IrregularTreeTest, EveryExitAlongAlternatingSpine) {
  using T = typename TypeParam::value_type;
  constexpr int n = 513;
  constexpr unsigned k = TestFixture::capacity;
  std::vector<NumericSplit<T>> splits;
  for (int i = 0; i < n; ++i) {
    const int next = i + 1 == n ? ~n : i + 1;
    if (i % 2) {
      splits.push_back({0, -T(i), next, ~i, true});
    } else {
      splits.push_back({255, T(i), ~i, next});
    }
  }
  std::vector<uint32_t> ids(n + 1, UINT32_MAX);
  const TypeParam tree(splits, ids);
  std::array<T, 256> row{};
  for (int i = 0; i <= n; ++i) {
    row[0] = -T(i);
    row[255] = T(i);
    ASSERT_EQ(ids.at(tree.evaluate(row)), unsigned(i));
    const auto visits = tree.visits(row);
    ASSERT_GE(visits, (std::min(i + 1, n) + k - 1) / k);
    ASSERT_LE(visits, tree.tile_count());
    if (i == n) {
      EXPECT_EQ(visits, tree.tile_count());
    }
  }
}

// In a heap-numbered tree each cut edge starts a tile at its child. Check
// every subset of edges, accumulating uncut component sizes bottom up.
uint64_t MinimumTileVisits(std::span<const uint32_t> weights, unsigned k) {
  const unsigned n = weights.size();
  uint64_t best = UINT64_MAX;
  std::vector<unsigned> sizes(n);
  for (unsigned cuts = 0; cuts < (1u << (n - 1)); ++cuts) {
    std::fill(sizes.begin(), sizes.end(), 1u);
    uint64_t cost = weights[0];
    for (unsigned i = n - 1; i > 0; --i) {
      if ((cuts >> (i - 1)) & 1) {
        cost += weights[i];
      } else if ((sizes[(i - 1) / 2] += sizes[i]) > k) {
        cost = UINT64_MAX;
        break;
      }
    }
    best = std::min(best, cost);
  }
  return best;
}

TYPED_TEST(IrregularTreeTest, WeightedVisitsMatchAllEdgeCuts) {
  using T = typename TypeParam::value_type;
  constexpr unsigned k = TestFixture::capacity;
  constexpr int n = k + 3;
  auto child = [](int i) { return i < n ? i : ~(i - n); };
  std::vector<NumericSplit<T>> splits;
  for (int i = 0; i < n; ++i) {
    splits.push_back({unsigned(i), 0, child(2 * i + 1), child(2 * i + 2)});
  }
  // One row per leaf. Change which end is hot without changing the tree.
  std::array<std::array<T, n>, n + 1> rows{};
  for (bool reverse : {false, true}) {
    std::array<uint32_t, n + 1> frequency;
    std::array<uint32_t, n> weights{};
    for (int leaf = 0; leaf <= n; ++leaf) {
      frequency[leaf] = 1u << (reverse ? n - leaf : leaf);
      for (int i = n + leaf; i > 0; i = (i - 1) / 2) {
        const int parent = (i - 1) / 2;
        rows[leaf][parent] = T(i % 2 == 0);
        weights[parent] += frequency[leaf];
      }
    }
    std::vector<uint32_t> ids(n + 1, UINT32_MAX);
    const TypeParam tree(splits, ids, weights);
    uint64_t cost = 0;
    for (int leaf = 0; leaf <= n; ++leaf) {
      ASSERT_EQ(ids.at(tree.evaluate(rows[leaf])), unsigned(leaf));
      cost += uint64_t(frequency[leaf]) * tree.visits(rows[leaf]);
    }
    EXPECT_EQ(cost, MinimumTileVisits(weights, k)) << reverse;
  }
}

TYPED_TEST(IrregularTreeTest, RejectsBadWeightsFeaturesAndVisitRows) {
  using T = typename TypeParam::value_type;
  NumericSplit<T> splits[] = {{0, 0, ~0, 1}, {255, 0, ~1, ~2}};
  const uint32_t weights[] = {3, 2, 1};
  const uint8_t flags[] = {1, 2};
  EXPECT_THROW((void)TypeParam(splits, {}, {}, flags), std::invalid_argument);
  EXPECT_THROW((void)TypeParam(splits, {}, {}, std::span(flags).first(1)),
               std::invalid_argument);
  EXPECT_THROW((void)TypeParam(splits, {}, weights), std::invalid_argument);
  EXPECT_THROW((void)TypeParam(splits, {}, std::span(weights).first(1)),
               std::invalid_argument);
  const TypeParam tree(splits);
  const std::array<T, 255> row{};
  EXPECT_THROW((void)tree.visits(row), std::invalid_argument);
  splits[1].feature = 256;
  EXPECT_THROW((void)TypeParam(splits), std::invalid_argument);
}

template <class T>
class ForestTest : public testing::Test {};
using Precisions = testing::Types<float, double>;
TYPED_TEST_SUITE(ForestTest, Precisions);

// Walk the original nodes and accumulate in source order without bins.
template <class T>
double SourceScore(const std::vector<std::vector<MixedSplit<T>>>& trees,
                   const std::vector<std::vector<double>>& values,
                   std::span<const T> row) {
  double sum = 0;
  for (size_t t = 0; t < trees.size(); ++t) {
    int index = trees[t].empty() ? -1 : 0;
    while (index >= 0) {
      const auto& [s, categories] = trees[t][index];
      const T x = row[s.feature];
      bool left;
      if (!categories.empty()) {
        left = std::ranges::find(categories, std::trunc(double(x))) !=
               categories.end();
      } else if (std::isnan(x)) {
        left = !s.nan_right;
      } else {
        left = s.strict ? x < s.threshold : x <= s.threshold;
      }
      index = left ? s.left : s.right;
    }
    sum += values[t][~index];
  }
  return sum;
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
  if constexpr (std::is_same_v<T, double>) {
    const PackedPathForest paths(trees, values);
    for (size_t i = 0; i < expected.size(); ++i) {
      ASSERT_EQ(paths.evaluate(std::span(rows).subspan(i * width, width)),
                expected[i])
          << i;
    }
  }
  const PackedBottomForest<T> batch(trees, values);
  for (size_t n :
       {0, 1, 31, 32, 33, 63, 64, 65, 255, 256, 257, 511, 512, 513}) {
    std::vector<double> out(n, NAN);
    batch.evaluate(std::span(rows).first(n * width), n, width, out);
    for (size_t i = 0; i < n; ++i) {
      ASSERT_EQ(out[i], expected[i]) << "n=" << n << " row=" << i;
    }
  }
}

constexpr Strategy kStrategies[]{Strategy::Auto, Strategy::Path,
                                 Strategy::BottomUp, Strategy::Cohort7,
                                 Strategy::Cohort15};

template <class T>
void CheckCohorts(const std::vector<std::vector<MixedSplit<T>>>& trees,
                  const std::vector<std::vector<double>>& values,
                  std::span<const T> profile,
                  size_t width,
                  const auto& check) {
  auto run = [&]<unsigned K>() {
    SCOPED_TRACE(K);
    auto test = [&]<MicroKernel kernel>() {
      SCOPED_TRACE(int(kernel));
      check(CohortForest<T, K, kernel>(trees, values, profile, width));
    };
    test.template operator()<MicroKernel::TopDown>();
    test.template operator()<MicroKernel::BottomUp>();
    test.template operator()<MicroKernel::PathMask>();
  };
  run.template operator()<7>();
  run.template operator()<15>();
  run.template operator()<31>();
}

TYPED_TEST(ForestTest, EngineStrategiesAndProfiles) {
  using T = TypeParam;
  const T inf = std::numeric_limits<T>::infinity();
  std::vector<std::vector<MixedSplit<T>>> trees{
      {},
      {{{2, 3, -1, -2, false, false}, {}}},
      {{{2, 3, -1, -2, false, true}, {}}},
      {{{2, 3, -1, -2, true, false}, {}}},
      {{{2, 3, -1, -2, true, true}, {}}},
      {{{2, 0, 2, 1}, {0, 3, 255}},
       {{0, 4, -3, -1, true, true}, {}},
       {{0, 0, -4, -2}, {1, 7, 255}}},
      {}};
  // Fill a 31-split tile while remaining within the small-tree limit.
  for (int i = 0; i < 31; ++i) {
    trees.back().push_back(
        {{0, T(i), ~i, i == 30 ? -32 : i + 1, bool(i & 1), bool(i & 2)}, {}});
  }
  std::mt19937 rng(429);
  std::vector<std::vector<double>> values;
  for (const auto& tree : trees) {
    auto& leaves = values.emplace_back(tree.size() + 1);
    for (double& value : leaves) {
      value = double(rng()) / 1234567.0 - 1700;
    }
  }
  const std::vector<T> domain{NAN,
                              -inf,
                              inf,
                              -1,
                              -0.75,
                              0,
                              1.5,
                              3,
                              std::nextafter(T(3), -inf),
                              std::nextafter(T(3), inf),
                              3.75,
                              4,
                              7,
                              15,
                              30,
                              255,
                              256};
  std::vector<T> rows;
  std::vector<double> expected;
  for (size_t i = 0; i < 513; ++i) {
    rows.insert(rows.end(), {domain[i / domain.size() % domain.size()], T(-99),
                             domain[i % domain.size()]});
    expected.push_back(SourceScore<T>(trees, values, std::span(rows).last(3)));
  }
  const auto check = [&](const auto& engine) {
    EXPECT_GT(engine.size_bytes(), 0u);
    for (size_t n :
         {0u, 1u, 7u, 16u, 33u, 255u, 256u, 257u, 511u, 512u, 513u}) {
      std::vector<double> out(n, NAN);
      engine.evaluate(std::span(rows).first(3 * n), n, 3, out);
      for (size_t i = 0; i < n; ++i) {
        ASSERT_EQ(out[i], expected[i]) << "n=" << n << " row=" << i;
      }
    }
  };
  // A skewed profile leaves most paths unseen during construction.
  for (bool profiled : {false, true}) {
    SCOPED_TRACE(profiled);
    const std::vector<T> profile(profiled ? 3 * 257 : 0, 3);
    const size_t width = profiled ? 3 : 0;
    for (Strategy strategy : kStrategies) {
      SCOPED_TRACE(int(strategy));
      check(InferenceEngine<T>(trees, values, strategy, profile, width));
    }
    CheckCohorts<T>(trees, values, profile, width, check);
  }
}

TYPED_TEST(ForestTest, CohortEveryExitAndDeepSpine) {
  using T = TypeParam;
  std::vector<std::vector<MixedSplit<T>>> trees(2);
  std::vector<std::vector<double>> values(2);
  // Five binary features select all 32 exits of one complete tile.
  auto child = [](int i) { return i < 31 ? i : ~(i - 31); };
  for (unsigned level = 0; level < 5; ++level) {
    for (int i = (1 << level) - 1; i < (2 << level) - 1; ++i) {
      trees[0].push_back({{level, 0, child(2 * i + 1), child(2 * i + 2)}, {}});
    }
  }
  for (int i = 0; i < 32; ++i) {
    values[0].push_back(i);
  }
  // Keep enough rows active to cross three tile boundaries even at K=31.
  for (int i = 0; i < 95; ++i) {
    trees[1].push_back({{5, T(i), ~i, i == 94 ? ~95 : i + 1}, {}});
  }
  for (int i = 0; i < 96; ++i) {
    values[1].push_back(32 * i);
  }
  std::vector<T> rows;
  std::vector<double> expected;
  for (int i = 0; i < 513; ++i) {
    for (int bit = 4; bit >= 0; --bit) {
      rows.push_back(T((i >> bit) & 1));
    }
    rows.push_back(T(std::min(i % 128, 95)));
    expected.push_back(SourceScore<T>(trees, values, std::span(rows).last(6)));
  }
  for (size_t n : {0u, 257u}) {
    SCOPED_TRACE(n);
    CheckCohorts<T>(trees, values, std::span(rows).first(6 * n), 6,
                    [&](const auto& forest) {
                      std::vector<double> out(expected.size(), NAN);
                      forest.evaluate(rows, out.size(), 6, out);
                      EXPECT_EQ(out, expected);
                    });
  }
}

TYPED_TEST(ForestTest, EngineSparseCategories) {
  using T = TypeParam;
  std::vector<std::vector<MixedSplit<T>>> trees{
      {{{0, 0, -2, -1}, {0, 7, 1000003}}}, {{{0, 0, -1, -2}, {7, 65537}}}};
  const std::vector<std::vector<double>> values{{1, 2}, {4, 8}};
  std::vector<T> rows{NAN,  INFINITY, -INFINITY, -1,      -0.5,          0,
                      7.75, 65537,    1000003,   1000004, T(4294967296.)};
  for (unsigned count : {0u, 300u}) {
    for (unsigned i = 0; i < count; ++i) {
      const unsigned id = 2000000 + 101 * i;
      trees[0][0].categories.push_back(id);
      if (i % 2) {
        trees[1][0].categories.push_back(id);
      }
      rows.insert(rows.end(), {T(id), T(id + 1)});
    }
    const InferenceEngine<T> engine(trees, values);
    std::vector<double> out(rows.size(), NAN);
    engine.evaluate(rows, rows.size(), 1, out);
    for (size_t i = 0; i < rows.size(); ++i) {
      ASSERT_EQ(out[i],
                SourceScore<T>(trees, values, std::span(rows).subspan(i, 1)))
          << "category=" << rows[i];
    }
  }
}

template <class T>
void CheckEngineCuts(int cuts) {
  // Keep individual trees small. Only the shared feature needs wide ranks.
  std::vector<std::vector<MixedSplit<T>>> trees;
  std::vector<std::vector<double>> values;
  for (int base = 0; base < cuts; base += 16) {
    auto& tree = trees.emplace_back();
    auto& leaves = values.emplace_back();
    for (int i = 0; i < 16; ++i) {
      tree.push_back({{0, T(base + i), ~i, i == 15 ? -17 : i + 1, bool(i & 1),
                       bool(i & 2)},
                      {}});
      leaves.push_back(i);
    }
    leaves.push_back(16);
  }
  const std::vector<T> rows{
      NAN,         -INFINITY,     -1,          0,       254,     255, 256, 257,
      T(cuts - 2), T(cuts - 1.5), T(cuts - 1), T(cuts), INFINITY};
  const InferenceEngine<T> engine(trees, values);
  std::vector<double> out(rows.size(), NAN);
  engine.evaluate(rows, rows.size(), 1, out);
  for (size_t i = 0; i < rows.size(); ++i) {
    ASSERT_EQ(out[i],
              SourceScore<T>(trees, values, std::span(rows).subspan(i, 1)))
        << "x=" << rows[i];
  }
}

TYPED_TEST(ForestTest, EngineWideRanks) {
  CheckEngineCuts<TypeParam>(272);
}

TEST(DecisionTreeScores, EngineBeyond16BitRanks) {
  CheckEngineCuts<double>(65536);
}

TYPED_TEST(ForestTest, EngineConstants) {
  const std::vector<std::vector<MixedSplit<TypeParam>>> trees(4);
  const std::vector<std::vector<double>> values{{1e20}, {1}, {-1e20}, {3}};
  for (Strategy strategy : kStrategies) {
    SCOPED_TRACE(int(strategy));
    const InferenceEngine<TypeParam> engine(trees, values, strategy);
    std::vector<double> out(257, NAN);
    engine.evaluate({}, out.size(), 0, out);
    EXPECT_EQ(out, std::vector<double>(out.size(), 3));
  }
}

TYPED_TEST(ForestTest, EngineInvalidInputs) {
  using T = TypeParam;
  using Engine = InferenceEngine<T>;
  std::vector<std::vector<MixedSplit<T>>> trees{{{{1, 0, -1, -2}, {}}}};
  const std::vector<std::vector<double>> values{{1, 2}};
  const std::array<T, 2> row{1, 2};
  std::array<double, 1> out{};
  const Engine engine(trees, values);
  EXPECT_THROW(engine.evaluate({}, 1, 2, out), std::invalid_argument);
  EXPECT_THROW(engine.evaluate(row, 1, 2, {}), std::invalid_argument);
  EXPECT_THROW(engine.evaluate(std::span(row).first(1), 1, 1, out),
               std::invalid_argument);
  for (size_t width : {0u, 1u, 3u}) {
    EXPECT_THROW((void)Engine(trees, values, Strategy::Auto, row, width),
                 std::invalid_argument);
  }
  EXPECT_THROW((void)Engine(trees, {}), std::invalid_argument);
  EXPECT_THROW((void)Engine(trees, {{1}}), std::invalid_argument);
  trees[0][0].split.threshold = NAN;
  EXPECT_THROW((void)Engine(trees, values), std::invalid_argument);
  trees[0][0].split = {1, 0, -1, -1};
  EXPECT_THROW((void)Engine(trees, values), std::invalid_argument);
}

template <class T, unsigned K>
void CheckBinnedSchedules() {
  SCOPED_TRACE(K);
  const T inf = std::numeric_limits<T>::infinity();
  // Repeat each comparison with both NaN directions. Feature 2 also has
  // categorical predicates, so a numeric rank alone cannot encode it.
  std::vector<std::vector<MixedSplit<T>>> trees{
      {},
      {},  // Long spine populated below.
      {{{2, 3, -1, -2, false, false}, {}}},
      {{{2, 3, -1, -2, false, true}, {}}},
      {{{2, 3, -1, -2, true, false}, {}}},
      {{{2, 3, -1, -2, true, true}, {}}},
      {{{2, 0, -2, -1}, {0, 3, 4095}}},
      {{{2, 0, 2, 1}, {1, 4095}},
       {{0, 4, -3, -1, true, true}, {}},
       {{0, 0, -4, -2}, {0, 7, 255}}},
      {{{2, -inf, -1, -2, false, false}, {}}},
      {{{2, inf, -1, -2, true, true}, {}}},
      {{{0, 0, -1, -2}, {0, 7, 255}}},
      {{{2, 0, -1, -2}, {7, 255, 512}}},
      {{{2, 0, -1, -2}, {3, 512, 4095}}}};

  // Force a multi-tile descent in the first full group. Probe every cut
  // from both sides, including the ranks beyond the 510-cut boundary.
  constexpr int cuts = 513;
  auto& spine = trees[1];
  std::vector<T> domain{NAN,  -inf, inf,     -1,   -0.75, -0.0,
                        0.75, 1.5,  3.5,     7.75, 255.5, 512.5,
                        4094, 4095, 4095.75, 4096, 65536};
  for (int i = 0; i < cuts; ++i) {
    const T x = T(i + 1);
    spine.push_back(
        {{0, x, ~i, i + 1 == cuts ? ~cuts : i + 1, bool(i & 1), bool(i & 2)},
         {}});
    domain.insert(domain.end(),
                  {std::nextafter(x, -inf), x, std::nextafter(x, inf)});
  }
  std::vector<std::vector<double>> values;
  std::mt19937 rng(481);
  for (const auto& tree : trees) {
    auto& leaves = values.emplace_back(tree.size() + 1);
    for (double& value : leaves) {
      value = double(rng()) / 1234567.0 - 1700;
    }
  }

  std::vector<T> rows;
  std::vector<double> expected;
  for (size_t i = 0; i < domain.size(); ++i) {
    rows.insert(rows.end(), {domain[i], T(-99), domain[domain.size() - 1 - i]});
    const auto row = std::span(rows).last(3);
    expected.push_back(SourceScore<T>(trees, values, row));
  }

  const BinnedForest<T, K> forest(trees, values);
  EXPECT_GT(forest.size_bytes(), 0u);
  ASSERT_GT(forest.bin_count(), 0u);
  std::vector<uint16_t> scratch(32 * forest.bin_count());
  for (size_t n : {0u, 1u, 3u, 4u, 5u, 7u, 8u, 9u, 15u, 16u, 17u, 31u, 32u, 33u,
                   63u, 64u, 65u, unsigned(domain.size())}) {
    std::vector<uint16_t> bins(n * forest.bin_count());
    forest.prepare(std::span(rows).first(n * 3), n, 3, bins);
    auto check = [&]<unsigned Trees, unsigned Samples>() {
      std::vector<double> out(n, NAN);
      forest.template score<Trees, Samples>(bins, out);
      for (size_t i = 0; i < n; ++i) {
        ASSERT_EQ(out[i], expected[i])
            << "trees=" << Trees << " samples=" << Samples << " n=" << n
            << " row=" << i;
      }
    };
    check.template operator()<1, 1>();
    check.template operator()<1, 4>();
    check.template operator()<1, 8>();
    check.template operator()<4, 1>();
    check.template operator()<4, 4>();
    check.template operator()<4, 8>();
    check.template operator()<8, 1>();
    check.template operator()<8, 4>();
    check.template operator()<8, 8>();
    for (unsigned cutoff : {0u, 4u, 32u}) {
      std::vector<double> out(n, NAN);
      forest.score_samples(bins, out, scratch, cutoff);
      for (size_t i = 0; i < n; ++i) {
        ASSERT_EQ(out[i], expected[i])
            << "cutoff=" << cutoff << " n=" << n << " row=" << i;
      }
    }
  }
}

TYPED_TEST(ForestTest, BinnedSchedulesAndTails) {
  CheckBinnedSchedules<TypeParam, 7>();
  CheckBinnedSchedules<TypeParam, 15>();
}

template <class T, unsigned K>
void CheckBinnedDivergence() {
  SCOPED_TRACE(K);
  // Read the low bit first so each full batch splits evenly for five levels.
  constexpr unsigned depth = 7;
  constexpr int leaves = 1 << depth;
  auto child = [](int i) { return i < leaves - 1 ? i : ~(i - (leaves - 1)); };
  std::vector<std::vector<MixedSplit<T>>> trees(1);
  for (unsigned level = 0; level < depth; ++level) {
    std::vector<uint32_t> categories;
    if (level % 2) {
      for (unsigned id = 0; id <= 512; ++id) {
        categories.push_back(id);
      }
      categories.push_back(1000000);
    }
    for (int i = (1 << level) - 1; i < (2 << level) - 1; ++i) {
      trees[0].push_back(
          {{level, 0, child(2 * i + 1), child(2 * i + 2)}, categories});
    }
  }
  std::vector<std::vector<double>> values(1);
  std::vector<T> rows;
  std::vector<double> expected;
  for (int i = 0; i < leaves; ++i) {
    values[0].push_back(i);
    int leaf = 0;
    for (unsigned level = 0; level < depth; ++level) {
      const int right = (i >> level) & 1;
      rows.push_back(level % 2 ? T(1000000 + right) : T(right));
      leaf = 2 * leaf + right;
    }
    expected.push_back(leaf);
  }
  const BinnedForest<T, K> forest(trees, values);
  std::vector<uint16_t> bins(leaves * forest.bin_count());
  forest.prepare(rows, leaves, depth, bins);
  std::vector<uint16_t> scratch(32 * forest.bin_count() + 1);
  for (unsigned cutoff : {0u, 4u, 32u}) {
    std::vector<double> out(leaves, NAN);
    forest.score_samples(bins, out, scratch, cutoff);
    EXPECT_EQ(out, expected) << cutoff;
  }
}

TYPED_TEST(ForestTest, BinnedSampleDivergence) {
  CheckBinnedDivergence<TypeParam, 7>();
  CheckBinnedDivergence<TypeParam, 15>();
}

TYPED_TEST(ForestTest, BinnedConstantSamples) {
  const std::vector<std::vector<MixedSplit<TypeParam>>> trees(3);
  const std::vector<std::vector<double>> values{{1.5}, {-4}, {0.25}};
  const BinnedForest<TypeParam, 7> forest(trees, values);
  ASSERT_EQ(forest.bin_count(), 0u);
  for (unsigned cutoff : {0u, 4u, 32u}) {
    std::vector<double> out(65, NAN);
    forest.score_samples({}, out, {}, cutoff);
    EXPECT_EQ(out, std::vector<double>(65, -2.25)) << cutoff;
  }
}

TYPED_TEST(ForestTest, BinnedSampleLengths) {
  const std::vector<std::vector<MixedSplit<TypeParam>>> trees{
      {{{0, 0, 1, -1}, {}}, {{1, 0, -2, -3}, {}}}};
  const std::vector<std::vector<double>> values{{1, 2, 3}};
  const BinnedForest<TypeParam, 7> forest(trees, values);
  const std::array<TypeParam, 2> row{};
  std::vector<uint16_t> bins(forest.bin_count());
  forest.prepare(row, 1, 2, bins);
  std::vector<uint16_t> scratch(32 * forest.bin_count());
  std::array<double, 1> out{NAN};
  forest.score_samples(bins, out, scratch);
  EXPECT_EQ(out[0], 2);
  scratch.pop_back();
  EXPECT_THROW(forest.score_samples(bins, out, scratch), std::invalid_argument);
  scratch.push_back(0);
  EXPECT_THROW(forest.score_samples(bins, {}, scratch), std::invalid_argument);
  bins.push_back(0);
  EXPECT_THROW(forest.score_samples(bins, out, scratch), std::invalid_argument);
  bins.resize(forest.bin_count() - 1);
  EXPECT_THROW(forest.score_samples(bins, out, scratch), std::invalid_argument);
}

template <class T, class Score>
void CheckBottomUpBatches(const BottomUpForest<T>& forest,
                          const std::vector<T>& domain,
                          Score score) {
  alignas(32) std::array<T, 770> storage;
  auto rows = std::span(storage).subspan(1);
  for (size_t i = 0; i < rows.size(); ++i) {
    rows[i] = domain[i % domain.size()];
  }
  for (size_t n : {15, 16, 17, 31, 32, 33, 63, 64, 65, 127, 128, 129, 255, 256,
                   257, 769}) {
    std::vector<double> out(n, NAN);
    forest.evaluate(rows.first(n), n, 1, out);
    for (size_t i = 0; i < n; ++i) {
      ASSERT_EQ(out[i], score(rows[i]))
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
    CheckBottomUpBatches(BottomUpForest<T>(trees, values), domain, [last](T x) {
      const T id = std::trunc(x);
      return id == 0 || id == 7 || id == last ? 1 : -1;
    });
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
    CheckBottomUpBatches(BottomUpForest<T>(trees, values), domain, [&](T x) {
      double sum = 0;
      for (size_t i = 0; i < trees.size(); ++i) {
        const auto& s = trees[i][0].split;
        if (std::isnan(x) ? !s.nan_right
            : s.strict    ? x < s.threshold
                          : x <= s.threshold) {
          sum += values[i][0];
        }
      }
      return sum;
    });
  }
}

TYPED_TEST(ForestTest, BatchOrderAndMaskBoundaries) {
  using T = TypeParam;
  const T inf = std::numeric_limits<T>::infinity();
  std::vector<std::vector<NumericSplit<T>>> trees{
      {}, {{1, -inf, ~0, ~1, true, false}}, {{0, 0, ~1, ~0, true, true}}};
  for (int n : {3, 17, 100}) {
    auto& chain = trees.emplace_back();
    for (int i = 0; i < n; ++i) {
      chain.push_back({unsigned(i % 3), T(i), ~i, i + 1 == n ? ~n : i + 1,
                       bool(i % 2), bool(i % 3)});
    }
  }
  BatchForest<T> masks(trees);
  typename BatchForest<T>::Scratch workspace(3);
  InterleavedForest<PackedTree<T>> packed(trees);
  InterleavedForest<TiledTree<T>> tiled(trees);
  std::vector<T> columns(64 * 3);
  for (unsigned n : {0u, 1u, 7u, 8u, 15u, 16u, 63u, 64u, 65u, 133u}) {
    std::vector<T> rows;
    std::vector<uint32_t> expected;
    for (unsigned i = 0; i < n; ++i) {
      const T x = i % 7 == 0 ? std::numeric_limits<T>::quiet_NaN() : T(i);
      const T row[] = {x, i % 5 == 0 ? -inf : x, inf};
      rows.insert(rows.end(), row, row + 3);
      for (const auto& splits : trees) {
        expected.push_back(ScalarTree<T>(splits).evaluate(row));
      }
    }
    auto check = [&](auto predict) {
      std::vector<uint32_t> out(expected.size(), UINT32_MAX);
      predict(out);
      EXPECT_EQ(out, expected) << n;
    };
    for (auto cutoff : {0u, 8u, 64u}) {
      check([&](auto& y) { masks.evaluate(rows, n, 3, y, workspace, cutoff); });
      check([&](auto& y) { packed.sliced(rows, n, 3, y, columns, cutoff); });
      check([&](auto& y) { tiled.sliced(rows, n, 3, y, columns, cutoff); });
    }
    check([&](auto& y) { tiled.blocked(rows, n, 3, y, 4); });
    EXPECT_THROW(packed.blocked(rows, n, 3, expected, 0),
                 std::invalid_argument);
    if (n) {
      EXPECT_THROW(packed.sliced(rows, n, 3, expected, {}),
                   std::invalid_argument);
      EXPECT_THROW(masks.evaluate(rows, n, 3, {}, workspace),
                   std::invalid_argument);
      EXPECT_THROW(tiled.blocked(rows, n, 2, expected), std::invalid_argument);
    }
  }
}

TYPED_TEST(ForestTest, PackedLimits) {
  using T = TypeParam;
  constexpr int n = sizeof(T) == 4 ? 255 : 65535;
  std::vector<NumericSplit<T>> splits;
  for (int i = 0; i < n; ++i) {
    splits.push_back({65535, T(i), ~i, i + 1 == n ? ~n : i + 1});
  }
  std::vector<uint32_t> ids(n + 1);
  const PackedTree<T> tree(splits, ids);
  std::vector<T> row(65536, T(n));
  EXPECT_EQ(ids.at(tree.evaluate(row)), unsigned(n));
  splits[0].feature = 65536;
  EXPECT_THROW((void)PackedTree<T>(splits), std::invalid_argument);
  splits[0].feature = 0;
  splits.back().right = n;
  splits.push_back({0, T(n), ~n, ~(n + 1)});
  EXPECT_THROW((void)PackedTree<T>(splits), std::invalid_argument);
}

TYPED_TEST(ForestTest, MixedDepthsAndOriginalOrder) {
  using T = TypeParam;
  const T inf = std::numeric_limits<T>::infinity();
  const T tiny = std::numeric_limits<T>::denorm_min();
  std::vector<T> values = {
      -inf, -std::numeric_limits<T>::max(),     -1, -tiny, -T{0}, T{0}, tiny, 1,
      inf,  std::numeric_limits<T>::quiet_NaN()};
  for (unsigned count : {0u, 1u, 7u, 17u, 39u}) {
    std::vector<std::vector<NumericSplit<T>>> trees(count);
    for (unsigned t = 0; t < count; ++t) {
      const int depth = t % 13;
      for (int i = 0; i < depth; ++i) {
        trees[t].push_back({(t + unsigned(i)) % 10, values[(t + i) % 9],
                            ~(depth - i), i + 1 == depth ? ~0 : i + 1,
                            bool((t + i) % 3), bool(t % 2)});
      }
    }
    HorizontalForest<T> horizontal(trees);
    typename HorizontalForest<T>::Scratch scratch(count);
    InterleavedForest<PackedTree<T>> packed(trees);
    InterleavedForest<TiledTree<T>> tiled(trees);
    std::vector<uint32_t> expected(count), out(count);
    for (T value : values) {
      std::vector<T> row(10, value);
      for (unsigned i = 0; i < count; ++i) {
        expected[i] = ScalarTree<T>(trees[i]).evaluate(row);
      }
      auto check = [&](auto predict) {
        std::fill(out.begin(), out.end(), UINT32_MAX);
        predict();
        EXPECT_EQ(out, expected);
      };
      for (unsigned cutoff : {0u, 2u, 64u}) {
        check([&] { horizontal.chunks(row, out, cutoff); });
        check([&] { horizontal.compact(row, out, scratch, cutoff); });
      }
      check([&] { packed.template evaluate<1>(row, out); });
      check([&] { packed.template evaluate<4>(row, out); });
      check([&] { tiled.template evaluate<8>(row, out); });
    }
    if (count > 1) {
      EXPECT_THROW(horizontal.chunks({}, out), std::invalid_argument);
      EXPECT_THROW(packed.evaluate({}, out), std::invalid_argument);
      EXPECT_THROW(tiled.evaluate(values, {}), std::invalid_argument);
      typename HorizontalForest<T>::Scratch small(0);
      EXPECT_THROW(horizontal.compact(values, out, small),
                   std::invalid_argument);
    }
  }
}

TEST(DecisionTreeDepth, EarlyLeavesAlongLongRightSpine) {
  constexpr int32_t n = 65537;
  std::vector<NumericSplit<double>> splits;
  for (int32_t i = 0; i < n; ++i) {
    splits.push_back({0, double(i), ~i, i + 1 == n ? ~n : i + 1});
  }
  std::vector<uint32_t> ids(n + 1);
  const TiledTree<double> tree(splits, ids);
  for (int32_t i : {0, 1, 2, 3, n - 2, n - 1, n}) {
    const double row[] = {double(i)};
    EXPECT_EQ(ids.at(tree.evaluate(row)), uint32_t(i));
  }
}

TEST(DecisionTreeFeature, ChecksWidthBeforeNarrowing) {
  using Narrow = TiledTree<float, 128>;
  using Wide = TiledTree<float, 128, uint16_t>;
  NumericSplit<float> splits[] = {{256, 0, ~0, ~1}};
  EXPECT_THROW((void)Narrow(splits), std::invalid_argument);
  uint32_t ids[] = {2, 2};
  const Wide tree(splits, ids);
  std::array<float, 257> row{};
  row[256] = 1;
  const auto id = tree.evaluate(row);
  ASSERT_LT(id, 2u);
  EXPECT_EQ(ids[id], 1u);
  splits[0].feature = 65536;
  EXPECT_THROW((void)Wide(splits), std::invalid_argument);
}

}  // namespace
}  // namespace pixie::decision_tree
