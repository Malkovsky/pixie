#include <gtest/gtest.h>
#include <pixie/tree/experimental/forest256_insert.h>
#include <pixie/tree/experimental/mutable_louds_tree256.h>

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
  words = {0, ~uint64_t{0}, 0, ~uint64_t{0}, 0, ~uint64_t{0}, 0,
           ~uint64_t{0}};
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

TEST(Forest256Insert, OwningApiNavigatesAfterRepeatedEdits) {
  pixie::tree::experimental::MutableLoudsTree256 forest;
  const auto root = forest.root();
  EXPECT_EQ(forest.size(), 1u);
  EXPECT_EQ(forest.parent(root), root);

  const auto left = forest.try_insert_leaf(root, 0);
  ASSERT_TRUE(left.has_value());
  const auto right = forest.try_insert_leaf(root, 1);
  ASSERT_EQ(right, 2u);
  ASSERT_EQ(forest.try_insert_leaf(*right, 0), 3u);

  const auto middle = forest.try_insert_leaf(root, 1);
  ASSERT_EQ(middle, 2u);
  EXPECT_EQ(forest.degree(root), 3u);
  EXPECT_EQ(forest.child(root, 0), *left);
  EXPECT_EQ(forest.child(root, 1), *middle);
  const auto current_right = forest.child(root, 2);
  EXPECT_EQ(current_right, *right + 1);
  EXPECT_EQ(forest.child(current_right, 0), 4u);

  const auto leaf = forest.try_insert_leaf(*middle, 0);
  ASSERT_EQ(leaf, 4u);
  EXPECT_EQ(forest.parent(*leaf), *middle);
  EXPECT_EQ(forest.child(*middle, 0), *leaf);
  EXPECT_EQ(forest.parent(5), current_right);
  EXPECT_EQ(forest.size(), 6u);
  EXPECT_EQ(forest.parentheses(), "(()(())(()))");
  EXPECT_EQ(forest.tree_path(*left, 5),
            (std::vector<std::size_t>{*left, root, current_right, 5}));
  for (std::size_t i = 0; i < forest.size(); ++i) {
    EXPECT_EQ(forest.number(forest.find_by_number(i)), i);
  }

  auto view = forest.navigate(root);
  const auto root_view = view;
  std::vector<std::size_t> children;
  view.for_each_child([&](std::size_t child) {
    children.push_back(child);
    view.reset(child);
  });
  EXPECT_EQ(children,
            (std::vector<std::size_t>{*left, *middle, current_right}));
  EXPECT_TRUE(root_view.is_root());
  EXPECT_EQ(view.number(), current_right);
  EXPECT_TRUE(view.is_last_child());
  EXPECT_EQ(view.first_child(), 5u);
  view.reset(*left);
  EXPECT_TRUE(view.is_leaf());
  EXPECT_THROW((void)view.first_child(), std::out_of_range);
  EXPECT_FALSE(view.is_last_child());
  EXPECT_EQ(view.next_sibling(), *middle);

  auto path = pixie::tree::experimental::MutableLoudsTree256::PathView(forest);
  path.move_to_first_child();
  path.move_to_next_sibling();
  path.move_to_first_child();
  EXPECT_EQ(path.node(), *leaf);
  path.move_to_parent();
  EXPECT_EQ(path.node(), *middle);
}

TEST(Forest256Insert, OwningApiChecksPositionsAndCapacity) {
  pixie::tree::experimental::MutableLoudsTree256 forest;
  const auto root = forest.root();
  EXPECT_EQ(forest.try_insert_leaf(1, 0), std::nullopt);
  EXPECT_EQ(forest.try_insert_leaf(root, 1), std::nullopt);
  EXPECT_EQ(forest.size(), 1u);
  EXPECT_THROW((void)forest.degree(1), std::out_of_range);
  EXPECT_THROW((void)forest.child(root, 0), std::out_of_range);
  EXPECT_THROW((void)forest.parent(1), std::out_of_range);

  for (std::size_t index = 1; index < 256; ++index) {
    ASSERT_EQ(forest.try_insert_leaf(root, index - 1), index);
  }
  ASSERT_EQ(forest.size(), 256u);
  EXPECT_EQ(forest.try_insert_leaf(root, 0), std::nullopt);
  EXPECT_EQ(forest.size(), 256u);
  EXPECT_EQ(forest.degree(root), 255u);
  EXPECT_EQ(forest.child(root, 0), 1u);
  EXPECT_EQ(forest.child(root, 254), 255u);
  EXPECT_EQ(forest.parent(255), root);
  EXPECT_EQ(forest.degree(255), 0u);
  EXPECT_TRUE(forest.is_last_child(255));
  EXPECT_THROW((void)forest.next_sibling(255), std::out_of_range);
  EXPECT_THROW((void)forest.child(root, 255), std::out_of_range);
  EXPECT_THROW((void)forest.parent(256), std::out_of_range);
}

TEST(Forest256Insert, BuildsAndEditsTreeFromBfsDegrees) {
  using Tree = pixie::tree::experimental::MutableLoudsTree256;
  const std::array<std::uint16_t, 4> degrees{2, 1, 0, 0};
  auto tree = Tree::from_bfs_degrees(degrees);
  EXPECT_EQ(tree.size(), degrees.size());
  EXPECT_EQ(tree.parentheses(), "((())())");

  const auto leaf = tree.try_insert_leaf(tree.root(), 1);
  ASSERT_EQ(leaf, 2u);
  EXPECT_EQ(tree.child(tree.root(), 1), *leaf);
  EXPECT_EQ(tree.parentheses(), "((())()())");
}

TEST(Forest256Insert, RejectsInvalidBfsDegrees) {
  using Tree = pixie::tree::experimental::MutableLoudsTree256;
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
