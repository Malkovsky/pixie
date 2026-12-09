#include <gtest/gtest.h>
#include <pixie/tree/experimental/forest256_insert.h>

#include <algorithm>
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
    std::size_t count = roots;
    std::mt19937 rng(static_cast<unsigned>(roots));

    while (count < 256) {
      const auto order = reference.bfs_order();
      const std::size_t parent = rng() % count;
      const std::size_t degree = reference.children[order[parent]].size();
      const std::size_t rank = rng() % (degree + 1);

      const std::size_t expected_index = reference.insert(parent, rank);
      const auto actual_index =
          insertion::insert_leaf_scalar(encoded, count, roots, parent, rank);

      ASSERT_TRUE(actual_index.has_value());
      EXPECT_EQ(*actual_index, expected_index);
      EXPECT_EQ(count, reference.children.size());
      const auto expected = reference.encode();
      EXPECT_TRUE(std::equal(std::begin(encoded.words), std::end(encoded.words),
                             std::begin(expected.words)))
          << "roots=" << roots << " count=" << count;
    }

    const auto before = encoded;
    EXPECT_EQ(insertion::insert_leaf_scalar(encoded, count, roots, 0, 0),
              std::nullopt);
    EXPECT_EQ(count, 256u);
    EXPECT_TRUE(std::equal(std::begin(encoded.words), std::end(encoded.words),
                           std::begin(before.words)));
  }
}

TEST(Forest256Insert, InsertsAcrossWideSiblingGroup) {
  ReferenceForest reference(1);
  auto encoded = reference.encode();
  std::size_t count = 1;

  while (count < 256) {
    const std::size_t degree = count - 1;
    const std::size_t rank =
        count % 3 == 0 ? 0 : (count % 3 == 1 ? degree / 2 : degree);
    const std::size_t expected_index = reference.insert(0, rank);
    const auto actual_index =
        insertion::insert_leaf_scalar(encoded, count, 1, 0, rank);

    ASSERT_TRUE(actual_index.has_value());
    EXPECT_EQ(*actual_index, expected_index);
    const auto expected = reference.encode();
    EXPECT_TRUE(std::equal(std::begin(encoded.words), std::end(encoded.words),
                           std::begin(expected.words)))
        << "count=" << count;
  }
}

TEST(Forest256Insert, RejectsInvalidPositionsWithoutMutation) {
  ReferenceForest reference(1);
  auto encoded = reference.encode();
  const auto before = encoded;
  std::size_t count = 1;

  EXPECT_THROW((void)insertion::insert_leaf_scalar(encoded, count, 1, 1, 0),
               std::out_of_range);
  EXPECT_THROW((void)insertion::insert_leaf_scalar(encoded, count, 1, 0, 1),
               std::out_of_range);
  EXPECT_THROW((void)insertion::insert_leaf_scalar(encoded, count, 2, 0, 0),
               std::invalid_argument);
  EXPECT_EQ(count, 1u);
  EXPECT_TRUE(std::equal(std::begin(encoded.words), std::end(encoded.words),
                         std::begin(before.words)));
}

}  // namespace
