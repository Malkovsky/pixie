#include <gtest/gtest.h>
#include <pixie/permutations/experimental/array_permutation256.h>
#include <pixie/permutations/experimental/simd_successor_permutation256.h>
#include <pixie/permutations/experimental/successor_permutation256.h>

#include <cstddef>
#include <cstdint>
#include <random>
#include <vector>

namespace {

using Permutation = pixie::experimental::SuccessorPermutation256<>;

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

TEST(SuccessorPermutation256, PreservesBothDirectionsAcrossSplits) {
  using pixie::experimental::SuccessorPermutation256;
  check_insertions<SuccessorPermutation256<3>>(4);
  check_insertions<SuccessorPermutation256<2>>(0);
  check_insertions<SuccessorPermutation256<254>>(254);
}

TEST(SimdSuccessorPermutation256, PreservesBothDirectionsAcrossSplits) {
  using pixie::experimental::SimdSuccessorPermutation256;
  check_insertions<SimdSuccessorPermutation256<3>>(4);
  check_insertions<SimdSuccessorPermutation256<2>>(0);
  check_insertions<SimdSuccessorPermutation256<254>>(254);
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

TEST(SuccessorPermutation256, RepeatedAppendFillsBlockDirectory) {
  check_repeated_append<Permutation>();
}

TEST(SimdSuccessorPermutation256, RepeatedAppendFillsBlockDirectory) {
  // With B=2 this reaches all 255 directory entries and the end position 255.
  check_repeated_append<pixie::experimental::SimdSuccessorPermutation256<2>>();
}

template <class Order>
class Permutation256Test : public testing::Test {};

using pixie::experimental::ArrayPermutation256;
using pixie::experimental::SimdSuccessorPermutation256;
using pixie::experimental::SuccessorPermutation256;

using Permutation256Orders = testing::Types<ArrayPermutation256<>,
                                            ArrayPermutation256<true>,
                                            SuccessorPermutation256<4>,
                                            SuccessorPermutation256<8>,
                                            SuccessorPermutation256<12>,
                                            SuccessorPermutation256<16>,
                                            SuccessorPermutation256<24>,
                                            SuccessorPermutation256<32>,
                                            SuccessorPermutation256<64>,
                                            SuccessorPermutation256<128>,
                                            SimdSuccessorPermutation256<4>,
                                            SimdSuccessorPermutation256<8>,
                                            SimdSuccessorPermutation256<12>,
                                            SimdSuccessorPermutation256<16>,
                                            SimdSuccessorPermutation256<24>,
                                            SimdSuccessorPermutation256<32>,
                                            SimdSuccessorPermutation256<64>,
                                            SimdSuccessorPermutation256<128>>;
TYPED_TEST_SUITE(Permutation256Test, Permutation256Orders);

TYPED_TEST(Permutation256Test, PreservesBothDirectionsAcrossInsertions) {
  check_insertions<TypeParam>(0);
  check_insertions<TypeParam>(33);
}

TYPED_TEST(Permutation256Test, VisitsHalfOpenRangesInOrder) {
  using Id = typename TypeParam::Id;
  TypeParam order;
  std::vector<Id> expected;
  const auto check_range = [&](std::size_t first, std::size_t last) {
    std::vector<Id> visited;
    order.for_each(first, last, [&](Id id) { visited.push_back(id); });
    EXPECT_EQ(visited, (std::vector<Id>(expected.begin() + first,
                                        expected.begin() + last)));
  };

  check_range(0, 0);
  for (std::size_t n = 0; n < 256; ++n) {
    const auto position = n / 2;
    const auto id = order.insert(position);
    expected.insert(expected.begin() + position, id);
  }
  check_range(0, 0);
  check_range(32, 32);
  check_range(256, 256);
  check_range(0, 256);
  check_range(17, 129);
  check_range(255, 256);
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

}  // namespace
