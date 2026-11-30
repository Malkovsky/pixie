#include <gtest/gtest.h>
#include <pixie/adapters/tree.h>
#include <pixie/file_archive.h>
#include <pixie/integer_vector/packed_monotone.h>
#include <pixie/io/mapped_file.h>
#include <pixie/permutations/static_permutation.h>
#include <pixie/rank_select/compressed.h>
#include <pixie/rank_select/support.h>
#include <pixie/rmm/btree.h>
#include <pixie/rmq/cartesian_hybrid_btree.h>
#include <pixie/tree/bp.h>
#include <pixie/tree/dfuds.h>
#include <pixie/tree/forest_cover.h>
#include <pixie/tree/louds.h>
#include <pixie/utils.h>

#include <array>
#include <filesystem>
#include <random>

#include "tree_encoding_test_utils.h"

namespace {
using pixie::DeserializationValidation;
using Compressed = pixie::RankSelectSupportCompressed<>;
using Baseline = pixie::RankSelectSupport<>;
using Rmm = pixie::RmMBTree<>;

template <class T>
std::vector<std::byte> save(const T& value) {
  pixie::VectorOutputSink sink;
  pixie::BinaryWriter writer(sink);
  value.serialize(writer);
  writer.finish();
  return sink.take();
}

TEST(ArtifactSerialization, ReadsTaggedCore100FixtureAndWritesCurrentHeaders) {
  using namespace pixie;
  const io::MappedFile fixture(std::filesystem::path(__FILE__).parent_path() /
                               "fixtures/core-v1.0.0.bin");
  BinaryReader input(fixture.as_bytes());
  auto check = [&]<class T>(const T& expected, ArtifactKind kind,
                            const auto&... context) {
    SCOPED_TRACE(static_cast<uint64_t>(kind));
    auto loaded =
        T::deserialize(input, context..., DeserializationValidation::kFull);
    auto bytes = save(loaded);
    EXPECT_EQ(bytes, save(expected));
    BinaryReader reader(bytes);
    auto header = inspect_artifact(reader);
    EXPECT_EQ(header.kind, kind);
    EXPECT_EQ(header.version, kind == ArtifactKind::kPackedVector ? 2 : 1);
    EXPECT_EQ(header.size_bytes, bytes.size());
    EXPECT_EQ(reader.position(), 0u);
  };
  const std::vector<uint64_t> values{0, 1, 1, 3}, words{1}, bp{3};
  check(PackedIntegerVector<>(values), ArtifactKind::kPackedVector);
  check(PackedMonotoneIntegerVector<>{PackedIntegerVector<>(values)},
        ArtifactKind::kMonotoneVector);
  check(Baseline(words, 3), ArtifactKind::kRankSelect, words);
  check(Compressed(words, 3), ArtifactKind::kCompressedRankSelect, words);
  check(Rmm(words, 3), ArtifactKind::kRmMBTree, words);
  check(tree::BPTree<Rmm>(bp, 2), ArtifactKind::kBPTree);
  check(tree::DFUDSTree<Rmm>(words, 2), ArtifactKind::kDFUDSTree);
  check(tree::LoudsTree<Baseline>(words, 2), ArtifactKind::kLOUDSTree);
  const std::vector<uint8_t> symbols{0, 1, 1, 0};
  check(WaveletTreeIndex<uint8_t, AlignedStorage>(2, symbols),
        ArtifactKind::kWaveletTree);
  check(FileArchive({{.path = "a", .content = {std::byte{1}}}}),
        ArtifactKind::kArchive);
  const std::vector<int64_t> numbers{4, -2, 1};
  check(rmq::CartesianHybridBTree<int64_t>(numbers),
        ArtifactKind::kCartesianRmq, numbers);
  EXPECT_TRUE(input.empty());
}

TEST(ArtifactSerialization, StaticPermutationValidatesBothDirections) {
  using namespace pixie;
  std::vector<uint64_t> forward{2, 0, 3, 1};
  auto bytes = save(StaticPermutation(forward));
  BinaryReader reader(bytes);
  EXPECT_EQ(inspect_artifact(reader).kind, ArtifactKind::kPermutation);
  auto restored = StaticPermutation::deserialize(reader);
  for (size_t i = 0; i < forward.size(); ++i) {
    EXPECT_EQ(restored[i], forward[i]);
    EXPECT_EQ(restored.inverse(forward[i]), i);
  }
  EXPECT_THROW(restored.inverse(4), std::out_of_range);
  ASSERT_EQ(bytes.size(), 40u);
  EXPECT_EQ(bytes[8], std::byte{2});
  EXPECT_EQ(bytes[32], std::byte{0x72});
  VectorOutputSink legacy_sink;
  BinaryWriter legacy_writer(legacy_sink);
  const auto start =
      detail::begin_frame(legacy_writer, ArtifactKind::kPermutation);
  legacy_writer.write_size(forward.size());
  PackedIntegerVector<>(forward).serialize(legacy_writer);
  detail::end_frame(legacy_writer, start);
  legacy_writer.finish();
  auto legacy = legacy_sink.take();
  BinaryReader legacy_reader(legacy);
  EXPECT_EQ(save(StaticPermutation::deserialize(legacy_reader)), bytes);
  // The v1 payload has its own element count. A well-formed nested vector
  // still cannot represent a permutation with a different outer count.
  legacy[24] = std::byte{3};
  BinaryReader mismatched(legacy);
  EXPECT_THROW(StaticPermutation::deserialize(mismatched),
               std::invalid_argument);
  EXPECT_EQ(mismatched.position(), 0u);
  EXPECT_THROW(restored[forward.size()], std::out_of_range);
  VectorOutputSink unaligned_sink;
  BinaryWriter unaligned(unaligned_sink);
  unaligned.write_u8(0);
  EXPECT_THROW(restored.serialize(unaligned), std::invalid_argument);
  bytes[32] = std::byte{0};
  BinaryReader bad(bytes);
  EXPECT_THROW(StaticPermutation::deserialize(bad), std::invalid_argument);
  EXPECT_EQ(bad.position(), 0u);
  for (auto n : {0, 1, 1000000}) {
    auto compact = save(StaticPermutation::identity(n));
    EXPECT_EQ(compact.size(), 32u);
    BinaryReader r(compact);
    auto id = StaticPermutation::deserialize(r);
    EXPECT_EQ(id.size(), size_t(n));
    if (n) {
      EXPECT_EQ(id.inverse(n - 1), size_t(n - 1));
    }
  }
  forward[1] = 4;
  EXPECT_THROW((void)StaticPermutation{forward}, std::invalid_argument);
}
// Both entry points commit the cursor only after validating the complete tree.
void expect_invalid_forest(const std::vector<std::byte>& bytes) {
  using Forest = pixie::tree::ForestCoverTree;
  pixie::BinaryReader reader(bytes);
  EXPECT_THROW(Forest::deserialize(reader), std::invalid_argument);
  EXPECT_EQ(reader.position(), 0u);
  std::span<const std::byte> remaining(bytes);
  EXPECT_THROW(Forest::deserialize(remaining), std::invalid_argument);
  EXPECT_EQ(remaining.size(), bytes.size());
}

TEST(ArtifactSerialization, ForestCoverPreservesUnitAndLocalNumbers) {
  using namespace pixie;
  using BP = tree::BPTree<Rmm>;
  std::mt19937_64 rng(391);
  for (size_t n : {0, 1, 127, 256, 4097}) {
    auto words = n ? EncodeReference<tree::detail::TreeEncodingKind::kBP>(
                         n, generate_random_tree(n, rng))
                   : std::vector<uint64_t>{};
    tree::ForestCoverTree original{BP(words, n)};
    const auto bytes = save(original);
    BinaryReader reader(bytes);
    EXPECT_EQ(inspect_artifact(reader).kind, ArtifactKind::kForestCoverTree);
    auto restored = tree::ForestCoverTree::deserialize(reader);
    EXPECT_TRUE(reader.empty());
    EXPECT_EQ(save(restored), bytes);
    EXPECT_EQ(original.unit_count(), restored.unit_count());
    for (size_t i = 0; i < n; ++i) {
      auto h = original.find_by_number(i);
      ASSERT_EQ(restored.find_by_number(i), h);
      ASSERT_EQ(original.parent(h), restored.parent(h));
      ASSERT_EQ(original.degree(h), restored.degree(h));
      for (size_t j = 0; j < original.degree(h); ++j) {
        ASSERT_EQ(original.child(h, j), restored.child(h, j));
      }
    }
    auto bad = bytes;
    bad[24] ^= std::byte{1};
    expect_invalid_forest(bad);
  }
}

TEST(ArtifactSerialization, InspectValidatesHeaderAndReportsFutureVersion) {
  using namespace pixie;
  auto original = save(StaticPermutation::identity(3));
  for (size_t offset : {0, 9, 10, 11, 12, 13, 14, 15, 16}) {
    auto bytes = original;
    bytes[offset] = std::byte{255};
    BinaryReader reader(bytes);
    EXPECT_THROW(inspect_artifact(reader), std::invalid_argument);
    EXPECT_EQ(reader.position(), 0u);
  }
  original[8] = std::byte{255};
  BinaryReader reader(original);
  EXPECT_EQ(inspect_artifact(reader).version, 255u);
  EXPECT_THROW(StaticPermutation::deserialize(reader), std::invalid_argument);
}

TEST(ArtifactSerialization, ForestCoverRejectsBrokenLinksAndEncoding) {
  using namespace pixie;
  using Forest = tree::ForestCoverTree;
  using BP = tree::BPTree<Rmm>;
  constexpr size_t n = 600;
  std::vector<std::vector<size_t>> edges(n, std::vector<size_t>{0});
  for (size_t i = 1; i < n; ++i) {
    edges[0].push_back(i);
  }
  auto words = EncodeReference<tree::detail::TreeEncodingKind::kBP>(n, edges);
  Forest tree{BP(words, n)};
  auto original = save(tree);
  BinaryReader header(original);
  header.skip(28);
  const auto units = header.read_u32(), portals = header.read_u32();
  ASSERT_GT(units, 1u);
  ASSERT_EQ(portals, 1u);
  const size_t key = 40 + 2 * units;
  const size_t stream = key + portals * 8;
  for (size_t offset : std::array<size_t, 5>{36, 41, key, key + 4, stream}) {
    auto bytes = original;
    bytes[offset] = std::byte{255};
    SCOPED_TRACE(offset);
    expect_invalid_forest(bytes);
  }
  std::span<const std::byte> remaining(original);
  // Leave the last child unit without a portal.
  ASSERT_GT(units, 2u);
  auto missing = original;
  missing[key + 4] = static_cast<std::byte>(units - 1);
  expect_invalid_forest(missing);
  auto loaded = Forest::deserialize(remaining);
  EXPECT_TRUE(remaining.empty());
  EXPECT_EQ(loaded.degree(loaded.root()), n - 1);
}

TEST(ArtifactSerialization, RejectsReservedAndLegacyHeaderFields) {
  using namespace pixie;
  const PackedIntegerVector<> vector(std::vector<uint64_t>{1, 2});
  const auto bytes = save(vector);
  for (size_t offset : {12, 24}) {
    auto bad = bytes;
    bad[offset] = std::byte{1};
    BinaryReader reader(bad);
    EXPECT_THROW(PackedIntegerVector<>::deserialize(reader),
                 std::invalid_argument);
    EXPECT_EQ(reader.position(), 0u);
  }
  const io::MappedFile fixture(std::filesystem::path(__FILE__).parent_path() /
                               "fixtures/core-v1.0.0.bin");
  BinaryReader input(fixture.as_bytes());
  PackedIntegerVector<>::deserialize(input);
  const auto legacy = input.remaining_bytes();
  for (size_t offset : {8, 12}) {
    std::vector<std::byte> bad(legacy.begin(), legacy.end());
    bad[offset] ^= std::byte{1};
    BinaryReader reader(bad);
    EXPECT_THROW(PackedMonotoneIntegerVector<>::deserialize(reader),
                 std::invalid_argument);
    EXPECT_EQ(reader.position(), 0u);
  }
}

TEST(ArtifactSerialization, RejectsInvalidForestUnitTopology) {
  using namespace pixie;
  using namespace pixie::tree;
  ForestCoverTree chain(OrderedAdjacency::from_edges({{0, 1}, {1, 2}}));
  const auto bytes = save(chain);
  // One two-byte unit descriptor follows the 40-byte header. Its six
  // topology bits encode the super-root followed by the three-node chain.
  ASSERT_EQ(bytes.at(42), std::byte{0x15});
  for (auto invalid : {0x55, 0x11, 0x35}) {
    auto bad = bytes;
    bad[42] = static_cast<std::byte>(invalid);
    expect_invalid_forest(bad);
  }
  // Redirect the first portal to node zero, which already has an in-unit child.
  OrderedAdjacency::Rows rows(600);
  for (size_t i = 1; i < rows.size(); ++i) {
    rows[i - 1].push_back(i);
  }
  ForestCoverTree multi{OrderedAdjacency(std::move(rows))};
  auto bad_portal = save(multi);
  const size_t first_key = 40 + 2 * multi.unit_count();
  ASSERT_GT(multi.unit_count(), 1u);
  std::fill_n(bad_portal.begin() + first_key, 4, std::byte{0});
  expect_invalid_forest(bad_portal);

  // The first unit must have a single root. Later portals must increase.
  auto bad_roots = save(multi);
  bad_roots[41] = std::byte{1};
  expect_invalid_forest(bad_roots);
  ASSERT_GT(multi.unit_count(), 2u);
  auto duplicate_key = save(multi);
  std::copy_n(duplicate_key.begin() + first_key, 4,
              duplicate_key.begin() + first_key + 8);
  expect_invalid_forest(duplicate_key);

  TreeTraversalContext<ForestCoverTree> context(chain);
  auto moved = std::move(context);
  EXPECT_EQ(moved.navigate_by_number(0).degree(), 1u);
  EXPECT_THROW(context.navigate_by_number(0), std::logic_error);
}

TEST(OrderedTree, DelegatesNavigationAndPreservesSiblingOrder) {
  using namespace pixie::tree;
  const auto source = OrderedAdjacency::from_parents({3, 3, 0});
  auto check = [&](auto delegate) {
    using T = decltype(delegate);
    using Plain = OrderedTree<T>;
    static_assert(std::is_empty_v<IdentityNumbering>);
    static_assert(std::is_base_of_v<TreeBase<Plain>, Plain>);

    const auto root = delegate.root();
    const auto left = delegate.child(root, 0);
    const auto right = delegate.child(root, 1);
    const auto leaf = delegate.first_child(left);
    std::array<uint64_t, 4> ids;
    ids[delegate.number(root)] = 3;
    ids[delegate.number(left)] = 0;
    ids[delegate.number(right)] = 1;
    ids[delegate.number(leaf)] = 2;
    const OrderedTree<const T&> plain(delegate);
    EXPECT_EQ(plain.child(plain.root(), 1), delegate.number(right));
    EXPECT_THROW((OrderedTree<const T&, pixie::StaticPermutation>(
                     delegate, pixie::StaticPermutation::identity(2))),
                 std::invalid_argument);

    const OrderedTree<T, pixie::StaticPermutation> tree(
        std::in_place, pixie::StaticPermutation(ids), source);
    EXPECT_EQ(tree.size(), 4u);
    EXPECT_EQ(tree.root(), 3u);
    EXPECT_EQ(tree.parent(3), 3u);
    EXPECT_EQ(tree.number(tree.find_by_number(1)), 1u);
    EXPECT_THROW(tree.find_by_number(4), std::out_of_range);
    auto view = tree.navigate(3);
    auto copy = view;
    EXPECT_TRUE(view.is_root());
    EXPECT_EQ(view.degree(), 2u);
    EXPECT_EQ(view.child(1), 1u);
    view.reset(view.first_child());
    EXPECT_EQ(view.number(), 0u);
    EXPECT_EQ(copy.node(), 3u);
    EXPECT_EQ(view.next_sibling(), 1u);
    EXPECT_FALSE(view.is_last_child());
    EXPECT_TRUE(tree.is_last_child(1));
    EXPECT_TRUE(tree.is_leaf(2));
    EXPECT_EQ(view.parent(), 3u);
    std::vector<size_t> children;
    copy.for_each_child([&](size_t n) { children.push_back(n); });
    EXPECT_EQ(children, (std::vector<size_t>{0, 1}));
    EXPECT_EQ(tree.tree_path(2, 1), (std::vector<size_t>{2, 0, 3, 1}));
    EXPECT_EQ(tree.parentheses(), "((())())");
  };
  check(BPTree<Rmm>(source));
  check(DFUDSTree<Rmm>(source));
  check(LoudsTree<>(source));
  check(ForestCoverTree(source));
}

TEST(ArtifactSerialization, RuntimeTreeComposesAcrossEncodings) {
  using namespace pixie::tree;
  using namespace pixie::adapters;
  const auto source = OrderedAdjacency::from_parents({3, 3, 0});
  for (const auto encoding : {"bp", "dfuds", "louds", "fc"}) {
    const auto [tree, perm] = RuntimeTree::build(source, encoding);
    EXPECT_EQ(perm[*tree.root()], 3u);
    const auto bytes = save(tree);
    pixie::BinaryReader reader(bytes);
    const auto restored = RuntimeTree::deserialize(reader);
    EXPECT_TRUE(reader.empty());
    EXPECT_EQ(restored.encoding(), encoding);
    const auto mapped = restored.with_permutation(
        std::make_shared<const pixie::StaticPermutation>(perm));
    const auto index = mapped.root_navigation_index();
    auto native =
        restored.traversal_context(NavigationUse::kQueries, {}, index);
    auto mapped_context =
        mapped.traversal_context(NavigationUse::kQueries, {}, index);
    EXPECT_EQ(perm[native.child(*native.root(), 0)],
              mapped_context.child(3, 0));
    EXPECT_EQ(mapped_context.path(2, 1), (std::vector<size_t>{2, 0, 3, 1}));
    const auto [converted, composed] = mapped.convert("dfuds");
    EXPECT_EQ(composed[*converted.root()], 3u);
    const auto ids = converted.path(composed.inverse(2), composed.inverse(1));
    std::vector<size_t> external;
    for (auto id : ids) {
      external.push_back(composed[id]);
    }
    EXPECT_EQ(external, (std::vector<size_t>{2, 0, 3, 1}));
  }
}

TEST(ArtifactSerialization, ValidatesDenseNumberedInputBeforeBuilding) {
  using pixie::tree::OrderedAdjacency;
  EXPECT_EQ(OrderedAdjacency({}).size(), 0u);
  EXPECT_EQ(OrderedAdjacency::from_edges({}).size(), 1u);
  EXPECT_EQ(OrderedAdjacency::from_parents({}).root(), 0u);
  EXPECT_THROW(OrderedAdjacency::from_parents({0}), std::invalid_argument);
  EXPECT_THROW(OrderedAdjacency::from_edges({{0, 1}, {1, 1}}),
               std::invalid_argument);
  EXPECT_THROW((OrderedAdjacency({{}, {2}, {1}})), std::invalid_argument);
}

}  // namespace
