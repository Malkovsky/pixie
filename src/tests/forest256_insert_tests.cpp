#include <gtest/gtest.h>
#include <pixie/tree/experimental/array_permutation256.h>
#include <pixie/tree/experimental/forest256_insert.h>
#include <pixie/tree/experimental/insert_only_permutation256.h>
#include <pixie/tree/experimental/mutable_louds_tree256.h>
#include <pixie/tree/experimental/simd_insert_only_permutation256.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <optional>
#include <random>
#include <stdexcept>
#include <vector>

namespace {

namespace forest256 = pixie::tree::detail::forest256;
namespace insertion = pixie::tree::experimental::forest256_insert;

#ifdef __AVX2__
TEST(Forest256Insert, Avx2BitInsertionMatchesScalar) {
  std::mt19937_64 rng(42);
  for (std::size_t sample = 0; sample < 8; ++sample) {
    std::array<uint64_t, 8> original;
    for (uint64_t& word : original) {
      word = rng();
    }
    for (std::size_t position = 0; position < 512; ++position) {
      for (bool bit : {false, true}) {
        auto scalar = original;
        auto avx2 = original;
        insertion::detail::insert_bit_scalar(scalar.data(), position, bit);
        insertion::detail::insert_bit_avx2(avx2.data(), position, bit);
        EXPECT_EQ(avx2, scalar) << "sample=" << sample
                                << " position=" << position << " bit=" << bit;
      }
    }
  }
}

#endif

TEST(Forest256Insert, PixieSelect0MatchesBitScan) {
  const auto check = [](const std::array<uint64_t, 8>& words) {
    std::size_t rank0 = 0;
    for (std::size_t position = 0; position < 512; ++position) {
      if (((words[position >> 6] >> (position & 63)) & 1ULL) == 0) {
        EXPECT_EQ(::select0_512(words.data(), rank0), position)
            << "zero-based rank=" << rank0;
        ++rank0;
      }
    }
  };

  std::array<uint64_t, 8> words{};
  check(words);
  words.fill(~uint64_t{0});
  check(words);
  words = {0, ~uint64_t{0}, 0, ~uint64_t{0}, 0, ~uint64_t{0}, 0, ~uint64_t{0}};
  check(words);
  std::mt19937_64 rng(44);
  for (std::size_t sample = 0; sample < 8; ++sample) {
    for (uint64_t& word : words) {
      word = rng();
    }
    check(words);
  }
}

struct ReferenceForest {
  explicit ReferenceForest(std::size_t roots)
      : children(roots), root_count(roots) {}

  std::vector<std::size_t> bfs_order() const {
    std::vector<std::size_t> order;
    for (std::size_t root = 0; root < root_count; ++root) {
      order.push_back(root);
    }
    for (std::size_t i = 0; i < order.size(); ++i) {
      for (std::size_t child : children[order[i]]) {
        order.push_back(child);
      }
    }
    return order;
  }

  forest256::LoudsForest256 encode() const {
    std::vector<uint16_t> degrees;
    for (std::size_t id : bfs_order()) {
      degrees.push_back(static_cast<uint16_t>(children[id].size()));
    }
    return forest256::encode_louds_forest256(root_count, degrees);
  }

  std::size_t insert(std::size_t parent, std::size_t rank) {
    const std::size_t parent_id = bfs_order()[parent];
    const std::size_t new_id = children.size();
    children.emplace_back();
    children[parent_id].insert(children[parent_id].begin() + rank, new_id);
    const auto order = bfs_order();
    return std::find(order.begin(), order.end(), new_id) - order.begin();
  }

  std::vector<std::vector<std::size_t>> children;
  std::size_t root_count;
};

TEST(Forest256Insert, MatchesReferenceThroughCapacity) {
  for (std::size_t roots : {1u, 3u}) {
    ReferenceForest reference(roots);
    auto encoded = reference.encode();
    auto avx2_encoded = encoded;
    std::size_t count = roots;
    std::size_t avx2_count = roots;
    std::mt19937 rng(static_cast<unsigned>(roots));

    while (count < 256) {
      const auto order = reference.bfs_order();
      const std::size_t parent = rng() % count;
      const std::size_t degree = reference.children[order[parent]].size();
      const std::size_t rank = rng() % (degree + 1);

      const std::size_t expected_index = reference.insert(parent, rank);
      const auto actual_index =
          insertion::insert_leaf_scalar(encoded, count, parent, rank);
      const auto select0_index = insertion::insert_leaf_select0(
          avx2_encoded, avx2_count, parent, rank);

      ASSERT_TRUE(actual_index.has_value());
      EXPECT_EQ(*actual_index, expected_index);
      EXPECT_EQ(select0_index, actual_index);
      EXPECT_EQ(avx2_count, count);
      EXPECT_EQ(count, reference.children.size());
      const auto expected = reference.encode();
      EXPECT_TRUE(std::equal(std::begin(encoded.words), std::end(encoded.words),
                             std::begin(expected.words)))
          << "roots=" << roots << " count=" << count;
      EXPECT_TRUE(std::equal(std::begin(avx2_encoded.words),
                             std::end(avx2_encoded.words),
                             std::begin(expected.words)))
          << "AVX2 roots=" << roots << " count=" << count;
    }

    const auto before = encoded;
    EXPECT_EQ(insertion::insert_leaf_scalar(encoded, count, 0, 0),
              std::nullopt);
    EXPECT_EQ(count, 256u);
    EXPECT_TRUE(std::equal(std::begin(encoded.words), std::end(encoded.words),
                           std::begin(before.words)));
    EXPECT_EQ(insertion::insert_leaf_select0(avx2_encoded, avx2_count, 0, 0),
              std::nullopt);
    EXPECT_EQ(avx2_count, 256u);
  }
}

TEST(Forest256Insert, InsertsAcrossWideSiblingGroup) {
  ReferenceForest reference(1);
  auto encoded = reference.encode();
  auto avx2_encoded = encoded;
  std::size_t count = 1;
  std::size_t avx2_count = 1;

  while (count < 256) {
    const std::size_t degree = count - 1;
    const std::size_t rank =
        count % 3 == 0 ? 0 : (count % 3 == 1 ? degree / 2 : degree);
    const std::size_t expected_index = reference.insert(0, rank);
    const auto actual_index =
        insertion::insert_leaf_scalar(encoded, count, 0, rank);
    const auto select0_index =
        insertion::insert_leaf_select0(avx2_encoded, avx2_count, 0, rank);

    ASSERT_TRUE(actual_index.has_value());
    EXPECT_EQ(*actual_index, expected_index);
    EXPECT_EQ(select0_index, actual_index);
    EXPECT_EQ(avx2_count, count);
    const auto expected = reference.encode();
    EXPECT_TRUE(std::equal(std::begin(encoded.words), std::end(encoded.words),
                           std::begin(expected.words)))
        << "count=" << count;
    EXPECT_TRUE(std::equal(std::begin(avx2_encoded.words),
                           std::end(avx2_encoded.words),
                           std::begin(expected.words)))
        << "AVX2 count=" << count;
  }
}

TEST(Forest256Insert, ReturnsNulloptForInvalidPositionsWithoutMutation) {
  ReferenceForest reference(1);
  auto encoded = reference.encode();
  const auto before = encoded;
  std::size_t count = 1;

  EXPECT_EQ(insertion::insert_leaf_scalar(encoded, count, 1, 0), std::nullopt);
  EXPECT_EQ(insertion::insert_leaf_scalar(encoded, count, 0, 1), std::nullopt);
  EXPECT_EQ(insertion::insert_leaf_select0(encoded, count, 1, 0), std::nullopt);
  EXPECT_EQ(insertion::insert_leaf_select0(encoded, count, 0, 1), std::nullopt);
  EXPECT_EQ(count, 1u);
  EXPECT_TRUE(std::equal(std::begin(encoded.words), std::end(encoded.words),
                         std::begin(before.words)));
}

using Tree = pixie::tree::experimental::MutableLoudsTree256;
using NodeId = Tree::NodeId;
using Permutation = pixie::tree::detail::InsertOnlyPermutation256<>;

template <class Order>
void check_insertions(std::size_t initial_size) {
  using Id = typename Order::Id;

  std::mt19937 rng(42);
  Order order(initial_size);
  std::vector<Id> expected;
  for (std::size_t i = 0; i < initial_size; ++i) {
    expected.push_back(Id{static_cast<std::uint8_t>(i)});
  }

  for (std::size_t n = initial_size; n < 256; ++n) {
    std::size_t position = rng() % (n + 1);
    if (n % 4 == 0) {
      position = 0;
    } else if (n % 4 == 1) {
      position = n;
    }

    const Id id{static_cast<std::uint8_t>(n)};
    ASSERT_EQ(order.insert(position), id);
    expected.insert(expected.begin() + position, id);
    ASSERT_EQ(order.size(), expected.size());
    for (std::size_t i = 0; i < expected.size(); ++i) {
      ASSERT_EQ(order.at(i), expected[i]);
      ASSERT_EQ(order.position_of(expected[i]), i);
      if (i > 0) {
        ASSERT_EQ(order.successor(expected[i - 1]), expected[i]);
      }
    }
  }
}

TEST(InsertOnlyPermutation256, PreservesBothDirectionsAcrossSplits) {
  using pixie::tree::detail::InsertOnlyPermutation256;
  check_insertions<InsertOnlyPermutation256<3>>(4);
  check_insertions<InsertOnlyPermutation256<2>>(0);
  check_insertions<InsertOnlyPermutation256<254>>(254);
}

TEST(SimdInsertOnlyPermutation256, PreservesBothDirectionsAcrossSplits) {
  using pixie::tree::detail::SimdInsertOnlyPermutation256;
  check_insertions<SimdInsertOnlyPermutation256<3>>(4);
  check_insertions<SimdInsertOnlyPermutation256<2>>(0);
  check_insertions<SimdInsertOnlyPermutation256<254>>(254);
}

template <class Order>
void check_repeated_append() {
  // Each split freezes a half-full left block and grows the rightmost one.
  Order order;
  for (std::size_t i = 0; i < 256; ++i) {
    ASSERT_EQ(order.insert(i).value, i);
  }
  for (std::size_t i = 0; i < order.size(); ++i) {
    const auto id = order.at(i);
    EXPECT_EQ(id.value, i);
    EXPECT_EQ(order.position_of(id), i);
  }
}

TEST(InsertOnlyPermutation256, RepeatedAppendFillsBlockDirectory) {
  check_repeated_append<Permutation>();
}

TEST(SimdInsertOnlyPermutation256, RepeatedAppendFillsBlockDirectory) {
  // With B=2 this reaches all 255 directory entries and the end position 255.
  check_repeated_append<pixie::tree::detail::SimdInsertOnlyPermutation256<2>>();
}

template <class Order>
class Permutation256Test : public testing::Test {};

using pixie::tree::detail::ArrayPermutation256;
using pixie::tree::detail::InsertOnlyPermutation256;
using pixie::tree::detail::SimdInsertOnlyPermutation256;

using Permutation256Orders = testing::Types<ArrayPermutation256<>,
                                            ArrayPermutation256<true>,
                                            InsertOnlyPermutation256<4>,
                                            InsertOnlyPermutation256<8>,
                                            InsertOnlyPermutation256<12>,
                                            InsertOnlyPermutation256<16>,
                                            InsertOnlyPermutation256<24>,
                                            InsertOnlyPermutation256<32>,
                                            InsertOnlyPermutation256<64>,
                                            InsertOnlyPermutation256<128>,
                                            SimdInsertOnlyPermutation256<4>,
                                            SimdInsertOnlyPermutation256<8>,
                                            SimdInsertOnlyPermutation256<12>,
                                            SimdInsertOnlyPermutation256<16>,
                                            SimdInsertOnlyPermutation256<24>,
                                            SimdInsertOnlyPermutation256<32>,
                                            SimdInsertOnlyPermutation256<64>,
                                            SimdInsertOnlyPermutation256<128>>;
TYPED_TEST_SUITE(Permutation256Test, Permutation256Orders);

TYPED_TEST(Permutation256Test, PreservesBothDirectionsAcrossInsertions) {
  check_insertions<TypeParam>(0);
  check_insertions<TypeParam>(33);
}

TYPED_TEST(Permutation256Test, BuildsIdentityThroughCapacity) {
  for (std::size_t n = 0; n <= 256; ++n) {
    TypeParam order(n);
    ASSERT_EQ(order.size(), n);
    for (std::size_t i = 0; i < n; ++i) {
      const typename TypeParam::Id id{static_cast<std::uint8_t>(i)};
      ASSERT_EQ(order.at(i), id);
      ASSERT_EQ(order.position_of(id), i);
    }
    if (n < 256) {
      const auto inserted = order.insert(n / 2);
      EXPECT_EQ(order.at(n / 2), inserted);
      EXPECT_EQ(order.position_of(inserted), n / 2);
    }
  }
}

TEST(Forest256Insert, OwningApiNavigatesAfterRepeatedEdits) {
  Tree tree;
  const auto root = tree.root();
  EXPECT_EQ(tree.size(), 1u);
  EXPECT_EQ(tree.parent(root), root);

  const auto left = tree.try_insert_leaf(root, 0).value();
  const auto right = tree.try_insert_leaf(root, 1).value();
  const auto middle = tree.try_insert_leaf(root, 1).value();
  EXPECT_EQ(tree.degree(root), 3u);
  EXPECT_EQ(tree.child(root, 0), left);
  EXPECT_EQ(tree.child(root, 1), middle);
  EXPECT_EQ(tree.child(root, 2), right);

  // The saved right ID has already changed BFS position. Its child will
  // shift again when we insert under the middle sibling.
  const auto right_leaf = tree.try_insert_leaf(right, 0).value();
  const auto leaf = tree.try_insert_leaf(middle, 0).value();
  EXPECT_EQ(tree.parent(leaf), middle);
  EXPECT_EQ(tree.child(middle, 0), leaf);
  EXPECT_EQ(tree.parent(right_leaf), right);
  EXPECT_EQ(tree.size(), 6u);
  EXPECT_EQ(tree.parentheses(), "(()(())(()))");
  EXPECT_EQ(tree.tree_path(left, right_leaf),
            (std::vector<NodeId>{left, root, right, right_leaf}));
  for (std::size_t i = 0; i < tree.size(); ++i) {
    EXPECT_EQ(tree.number(tree.find_by_number(i)), i);
  }

  auto view = tree.navigate(root);
  const auto root_view = view;
  std::vector<NodeId> children;
  view.for_each_child([&](NodeId child) {
    children.push_back(child);
    view.reset(child);
  });
  EXPECT_EQ(children, (std::vector<NodeId>{left, middle, right}));
  EXPECT_TRUE(root_view.is_root());
  EXPECT_EQ(view.node(), right);
  EXPECT_EQ(view.number(), 2u);
  EXPECT_TRUE(view.is_last_child());
  EXPECT_EQ(view.first_child(), right_leaf);
  view.reset(left);
  EXPECT_TRUE(view.is_leaf());
  EXPECT_THROW((void)view.first_child(), std::out_of_range);
  EXPECT_FALSE(view.is_last_child());
  EXPECT_EQ(view.next_sibling(), middle);

  Tree::PathView path(tree);
  path.move_to_first_child();
  path.move_to_next_sibling();
  path.move_to_first_child();
  EXPECT_EQ(path.node(), leaf);
  path.move_to_parent();
  EXPECT_EQ(path.node(), middle);
}

TEST(Forest256Insert, StableIdsMatchReferenceThroughCapacity) {
  Tree tree;
  ReferenceForest reference(1);
  std::mt19937 rng(43);
  while (tree.size() < 256) {
    const auto order = reference.bfs_order();
    const auto position = rng() % order.size();
    const auto parent = tree.find_by_number(order[position]);
    const auto rank = rng() % (reference.children[order[position]].size() + 1);
    const auto expected_id = tree.size();

    reference.insert(position, rank);
    const auto leaf = tree.try_insert_leaf(parent, rank);
    ASSERT_TRUE(leaf.has_value());
    ASSERT_EQ(tree.number(*leaf), expected_id);
    ASSERT_EQ(tree.size(), reference.children.size());

    for (std::size_t i = 0; i < tree.size(); ++i) {
      const auto node = tree.find_by_number(i);
      const auto view = tree.navigate(node);
      const auto& children = reference.children[i];
      ASSERT_EQ(view.degree(), children.size());
      for (std::size_t j = 0; j < children.size(); ++j) {
        const auto child = view.child(j);
        ASSERT_EQ(tree.number(child), children[j]);
        ASSERT_EQ(tree.parent(child), node);
      }
    }
  }
}

TEST(Forest256Insert, OwningApiChecksPositionsAndCapacity) {
  Tree tree;
  const auto root = tree.root();
  const auto invalid = NodeId{1};
  EXPECT_EQ(tree.try_insert_leaf(invalid, 0), std::nullopt);
  EXPECT_EQ(tree.try_insert_leaf(root, 1), std::nullopt);
  EXPECT_EQ(tree.size(), 1u);
  EXPECT_THROW((void)tree.degree(invalid), std::out_of_range);
  EXPECT_THROW((void)tree.child(root, 0), std::out_of_range);
  EXPECT_THROW((void)tree.parent(invalid), std::out_of_range);

  // Insert at the front so ID 255 has a successor and the tail has ID 1.
  for (std::size_t i = 1; i < 256; ++i) {
    ASSERT_EQ(tree.try_insert_leaf(root, 0),
              NodeId{static_cast<std::uint8_t>(i)});
  }
  ASSERT_EQ(tree.size(), 256u);
  const auto view = tree.navigate(root);
  EXPECT_EQ(tree.try_insert_leaf(root, 0), std::nullopt);
  EXPECT_EQ(tree.size(), 256u);
  EXPECT_EQ(tree.degree(root), 255u);
  EXPECT_EQ(view.first_child(), NodeId{255});
  EXPECT_EQ(tree.parent(NodeId{255}), root);
  EXPECT_EQ(tree.degree(NodeId{255}), 0u);
  EXPECT_TRUE(tree.is_last_child(NodeId{1}));
  EXPECT_THROW((void)tree.next_sibling(NodeId{1}), std::out_of_range);
  EXPECT_THROW((void)tree.child(root, 255), std::out_of_range);
  EXPECT_THROW((void)tree.find_by_number(256), std::out_of_range);

  std::size_t expected = 255;
  tree.for_each_child(
      root, [&](NodeId child) { EXPECT_EQ(tree.number(child), expected--); });
  EXPECT_EQ(expected, 0u);
}

TEST(Forest256Insert, BuildsAndEditsTreeFromBfsDegrees) {
  const std::array<std::uint16_t, 4> degrees{2, 1, 0, 0};
  auto tree = Tree::from_bfs_degrees(degrees);
  EXPECT_EQ(tree.size(), degrees.size());
  EXPECT_EQ(tree.parentheses(), "((())())");

  const auto right = tree.child(tree.root(), 1);
  EXPECT_EQ(right, NodeId{2});
  const auto leaf = tree.try_insert_leaf(tree.root(), 1);
  ASSERT_EQ(leaf, NodeId{4});
  EXPECT_EQ(tree.child(tree.root(), 1), *leaf);
  EXPECT_EQ(tree.next_sibling(*leaf), right);
  EXPECT_EQ(tree.parentheses(), "((())()())");
}

TEST(Forest256Insert, RejectsInvalidBfsDegrees) {
  const std::array<std::uint16_t, 257> oversized{};
  const std::array<std::uint16_t, 3> disconnected{0, 2, 0};
  const std::array<std::uint16_t, 2> too_many_children{2, 0};
  EXPECT_THROW(Tree::from_bfs_degrees({}), std::invalid_argument);
  EXPECT_THROW(Tree::from_bfs_degrees(oversized), std::invalid_argument);
  EXPECT_THROW(Tree::from_bfs_degrees(disconnected), std::invalid_argument);
  EXPECT_THROW(Tree::from_bfs_degrees(too_many_children),
               std::invalid_argument);
}

}  // namespace
