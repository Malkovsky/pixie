#include <gtest/gtest.h>
#include <pixie/adapters/tree_display.h>
#include <pixie/io/artifact_file.h>
#include <pixie/io/staged_artifact.h>

#include <sstream>

namespace {
using namespace pixie::adapters;
using pixie::tree::OrderedAdjacency;
using Nodes = std::vector<size_t>;

// External IDs deliberately disagree with both preorder and breadth-first IDs.
const OrderedAdjacency example({{2}, {}, {}, {0, 1}});
RuntimeTree mapped_tree(std::string_view encoding) {
  auto [tree, ids] = RuntimeTree::build(example, encoding);
  return tree.with_permutation(
      std::make_shared<const pixie::StaticPermutation>(std::move(ids)));
}

TEST(RuntimeAdapter, NavigationAndInspectionPreserveExternalIds) {
  for (auto encoding : {"bp", "dfuds", "louds", "fc"}) {
    SCOPED_TRACE(encoding);
    const auto tree = mapped_tree(encoding);
    auto check = [](auto& reader) {
      EXPECT_EQ(reader.size(), 4u);
      EXPECT_EQ(reader.root(), 3u);
      EXPECT_FALSE(reader.parent(3));
      EXPECT_EQ(reader.parent(2), 0u);
      EXPECT_EQ(reader.degree(3), 2u);
      EXPECT_EQ(reader.child(3, 1), 1u);
      EXPECT_EQ(reader.children(3), (Nodes{0, 1}));
      EXPECT_EQ(reader.path(2, 1), (Nodes{2, 0, 3, 1}));
    };
    check(tree);
    EXPECT_THROW(tree.child(0, 1), std::out_of_range);
    auto context = tree.traversal_context();
    check(context);
    const auto previous = context.allocated_bytes();
    const auto part = context.scan(3);
    ASSERT_TRUE(part);
    EXPECT_EQ(part->source_tree().root(), 3u);
    EXPECT_EQ(context.allocated_bytes(), previous);
    EXPECT_EQ(part->root_count(), 1u);
    check(*part);
    Nodes ids;
    for (size_t i = 0; i < part->size(); ++i) {
      auto n = part->node_at(i);
      EXPECT_TRUE(part->children_complete(n));
      ids.push_back(n);
    }
    std::sort(ids.begin(), ids.end());
    EXPECT_EQ(ids, (Nodes{0, 1, 2, 3}));
    EXPECT_THROW(part->child(3, 2), std::out_of_range);
    ASSERT_TRUE(context.fetch(3));
    EXPECT_TRUE(context.fetch(2));
    EXPECT_GT(context.allocated_bytes(), 0u);
    check(context);
    EXPECT_THROW(context.fetch(4), std::out_of_range);
    auto zero = tree.traversal_context(NavigationUse::kQueries, 0);
    EXPECT_FALSE(zero.fetch(3));
    check(zero);
    auto index = tree.root_navigation_index();
    EXPECT_GT(index->allocated_bytes(), 0u);
    auto indexed = tree.traversal_context(NavigationUse::kQueries, 0, index);
    check(indexed);
    EXPECT_THROW(indexed.child(3, 2), std::out_of_range);
    EXPECT_THROW(mapped_tree(encoding).traversal_context(
                     NavigationUse::kQueries, {}, index),
                 std::invalid_argument);
  }
}

TEST(RuntimeAdapter, MicrotreeMissKeepsRetainedSubtreeAndScanIsDetached) {
  OrderedAdjacency::Rows chain(400);
  for (size_t i = 1; i < chain.size(); ++i) {
    chain[i - 1].push_back(i);
  }
  for (auto encoding : {"bp", "dfuds"}) {
    auto [tree, ids] = RuntimeTree::build(OrderedAdjacency(chain), encoding);
    auto context = tree.traversal_context();
    EXPECT_FALSE(context.scan(0));
    for (size_t i = 0; i < 12; ++i) {
      EXPECT_EQ(context.degree(0), 1u);
    }
    for (size_t i = 0; i < 20; ++i) {
      EXPECT_EQ(context.child(i, 0), i + 1);
    }
    EXPECT_EQ(context.degree(390), 1u);
    EXPECT_THROW(context.child(390, 1), std::out_of_range);
    EXPECT_EQ(context.child(390, 0), 391u);
    for (size_t i = 0; i < 8; ++i) {
      EXPECT_EQ(context.degree(390), 1u);
    }
    EXPECT_GT(context.allocated_bytes(), 0u);
    auto part = context.scan(390);
    ASSERT_TRUE(part);
    EXPECT_THROW(part->degree(389), std::out_of_range);
    EXPECT_FALSE(context.fetch(0));
    EXPECT_EQ(context.path(399, 390).size(), 10u);
    EXPECT_EQ(context.path(390, 389), (Nodes{390, 389}));
    EXPECT_EQ(context.parent(390), 389u);
    ASSERT_TRUE(context.fetch(340));
    EXPECT_EQ(part->size(), 10u);
    EXPECT_EQ(part->root(), 390u);
    auto tiny = tree.traversal_context(NavigationUse::kQueries, 1);
    EXPECT_FALSE(tiny.fetch(390));
    EXPECT_EQ(tiny.allocated_bytes(), 0u);
  }
}

TEST(RuntimeAdapter, SparseRootIndexFallsBackAcrossPrefixBoundary) {
  const auto tree = mapped_tree("bp");
  auto index = tree.root_navigation_index(
      3 * (sizeof(OrdinalPart::Row) + sizeof(size_t)));
  auto context = tree.traversal_context(NavigationUse::kQueries, 0, index);
  EXPECT_EQ(context.child(3, 1), 1u);
  EXPECT_EQ(context.degree(0), 1u);
  EXPECT_EQ(context.parent(2), 0u);
  EXPECT_EQ(context.path(2, 1), (Nodes{2, 0, 3, 1}));
  EXPECT_EQ(context.path(1, 2), (Nodes{1, 3, 0, 2}));
  EXPECT_EQ(tree.root_navigation_index(0)->allocated_bytes(), 0u);
}

TEST(RuntimeAdapter, IncompleteLoudsRowFallsBackToFullNavigation) {
  OrderedAdjacency::Rows rows(320);
  for (size_t i = 1; i < rows.size(); ++i) {
    rows[0].push_back(i);
  }
  auto [tree, ids] =
      RuntimeTree::build(OrderedAdjacency(std::move(rows)), "louds");
  auto context = tree.traversal_context();
  const auto part = context.scan(0);
  ASSERT_TRUE(part);
  EXPECT_FALSE(part->children_complete(0));
  EXPECT_LT(part->degree(0), 319u);
  ASSERT_TRUE(context.fetch(0));
  EXPECT_EQ(context.degree(0), 319u);
  EXPECT_EQ(context.child(0, 318), 319u);
  EXPECT_EQ(context.children(0), tree.children(0));
  EXPECT_EQ(context.parent(319), 0u);
}

TEST(RuntimeAdapter, SparseInspectionRejectsNodesBetweenSiblingRuns) {
  // Under LOUDS the other root child separates node 1 from its children.
  const auto tree = RuntimeTree::build(example, "louds").first;
  auto ctx = tree.traversal_context();
  const auto part = ctx.scan(1);
  ASSERT_TRUE(part);
  ASSERT_EQ(part->size(), 2u);
  EXPECT_EQ(part->node_at(1), 3u);
  EXPECT_EQ(part->child(1, 0), 3u);
  EXPECT_EQ(part->parent(3), 1u);
  EXPECT_THROW(part->degree(2), std::out_of_range);
  EXPECT_THROW(part->degree(4), std::out_of_range);
  EXPECT_TRUE(ctx.fetch(1));
  EXPECT_EQ(ctx.path(2, 3), tree.path(2, 3));
}

template <class T>
std::string render(T& reader,
                   TreeDisplayFormat format,
                   size_t limit = 50,
                   std::optional<size_t> root = {}) {
  std::ostringstream out;
  write_tree_display(out, reader, format, root, limit);
  return out.str();
}

TEST(RuntimeAdapter, DrawsOrderedLevelsAndDistinguishesOmittedChildren) {
  const auto tree = mapped_tree("bp");
  const auto text = TreeDisplayFormat::kText, dot = TreeDisplayFormat::kDot;
  EXPECT_EQ(render(tree, text), " 3\n┌┴─┐\n0  1\n│\n2\n");
  EXPECT_EQ(render(tree, text, 5, 0), "0\n│\n2\n");
  EXPECT_NE(render(tree, dot, 2).find("n3 -> omitted_3;"), std::string::npos);
  EXPECT_THROW(render(tree, text, 0), std::invalid_argument);
  EXPECT_THROW(render(tree, text, 3, 4), std::out_of_range);
  auto wide = OrderedAdjacency::Rows(601);
  for (size_t i = 1; i < wide.size(); ++i) {
    wide[0].push_back(i);
  }
  auto [forest, ids] = RuntimeTree::build(OrderedAdjacency(wide), "fc");
  auto ctx = forest.traversal_context();
  const auto root = ctx.scan(*forest.root());
  ASSERT_TRUE(root);
  EXPECT_FALSE(root->children_complete(*root->root()));
  EXPECT_NE(render(*root, text).find('*'), std::string::npos);
  EXPECT_NE(render(*root, dot).find("color=\"red\""), std::string::npos);
  const auto leaves = ctx.scan(forest.child(*forest.root(), 0));
  ASSERT_TRUE(leaves);
  ASSERT_GT(leaves->root_count(), 1u);
  EXPECT_NE(render(*leaves, text, 2).find("..."), std::string::npos);
  EXPECT_NE(render(*leaves, dot, 2).find("omitted_roots"), std::string::npos);
  EXPECT_EQ(render(*leaves, text, 1, leaves->root()),
            std::to_string(*leaves->root()) + "\n");
}

TEST(RuntimeAdapter, CompletePartAndTreeRenderIdenticalSubtrees) {
  // Four siblings exercise lateral junctions; node 4 adds a third level.
  auto tree = RuntimeTree::build(OrderedAdjacency::from_edges(
                                     {{0, 1}, {0, 2}, {0, 3}, {0, 4}, {4, 5}}),
                                 "bp")
                  .first;
  auto ctx = tree.traversal_context();
  const auto part = ctx.scan(0);
  ASSERT_TRUE(part);
  for (auto format : {TreeDisplayFormat::kText, TreeDisplayFormat::kDot}) {
    for (size_t limit : {1u, 3u, 6u}) {
      EXPECT_EQ(render(*part, format, limit), render(tree, format, limit));
      EXPECT_EQ(render(*part, format, limit, 4),
                render(tree, format, limit, 4));
    }
    EXPECT_THROW(render(*part, format, 0), std::invalid_argument);
  }
  auto text = render(*part, TreeDisplayFormat::kText);
  EXPECT_NE(text.find("┬"), std::string::npos);
  EXPECT_NE(text.find("│"), std::string::npos);
}

TEST(RuntimeAdapter, RejectsInvalidNumberingInputAndHandlesEmptyTree) {
  auto wrong = std::make_shared<pixie::StaticPermutation>();
  EXPECT_THROW(RuntimeTree::build(example, "bp", wrong.get()),
               std::invalid_argument);
  EXPECT_THROW(mapped_tree("bp").with_permutation(wrong),
               std::invalid_argument);
  EXPECT_THROW(RuntimeTree::build(example, "other"), std::invalid_argument);
  EXPECT_THROW(OrderedAdjacency::from_edges({{0, 2}}), std::invalid_argument);
  EXPECT_THROW(OrderedAdjacency::from_edges({{2, 0}}), std::invalid_argument);
  EXPECT_THROW(OrderedAdjacency::from_parents({2}), std::invalid_argument);
  EXPECT_THROW((OrderedAdjacency(OrderedAdjacency::Rows(2))),
               std::invalid_argument);
  EXPECT_THROW((OrderedAdjacency(OrderedAdjacency::Rows{{0}})),
               std::invalid_argument);
  for (auto encoding : {"bp", "dfuds", "fc", "louds"}) {
    auto [empty, ids] = RuntimeTree::build(OrderedAdjacency({}), encoding);
    EXPECT_FALSE(empty.root());
    EXPECT_TRUE(render(empty, TreeDisplayFormat::kText).empty());
    auto ctx = empty.traversal_context();
    EXPECT_FALSE(ctx.root());
    EXPECT_THROW(ctx.fetch(0), std::out_of_range);
  }
}

class ArtifactFileTest : public ::testing::Test {
 protected:
  std::filesystem::path dir;
  void SetUp() override {
    auto path =
        (std::filesystem::temp_directory_path() / "pixie-adapters-XXXXXX")
            .string();
    ASSERT_NE(::mkdtemp(path.data()), nullptr);
    dir = path;
  }
  void TearDown() override {
    if (!dir.empty()) {
      std::filesystem::remove_all(dir);
    }
  }
};

TEST_F(ArtifactFileTest, LoadedTreesRetainBackingAcrossReplacement) {
  using namespace pixie::io;
  const auto path = dir / "tree", permutation = dir / "ids";
  for (auto encoding : {"bp", "dfuds", "louds", "fc"}) {
    auto [tree, ids] = RuntimeTree::build(example, encoding);
    StagedArtifact topology(path, tree), numbering(permutation, ids);
    topology.commit_pair(numbering);
    for (auto mode : {"ram", "mmap"}) {
      const auto loaded = ArtifactFile(path, mode).tree();
      EXPECT_EQ(loaded.encoding(), encoding);
      EXPECT_THROW(ArtifactFile(path, mode).permutation(),
                   std::invalid_argument);
      auto p = ArtifactFile(permutation, mode).permutation();
      EXPECT_EQ(p[*loaded.root()], 3u);
      EXPECT_THROW(ArtifactFile(permutation, mode).tree(),
                   std::invalid_argument);
      auto ctx = loaded.traversal_context();
      ASSERT_TRUE(ctx.scan(*ctx.root()));
      auto mapped = loaded.with_permutation(
          std::make_shared<const pixie::StaticPermutation>(std::move(p)));
      for (const auto& view : {loaded, mapped}) {
        auto root = *view.root();
        EXPECT_FALSE(view.parent(root));
        const auto first = view.child(root, 0);
        EXPECT_EQ(view.parent(first), root);
        EXPECT_EQ(view.path(first, root), (Nodes{first, root}));
        EXPECT_EQ(view.children(root).front(), first);
        EXPECT_THROW(view.child(root, 2), std::out_of_range);
      }
      StagedArtifact(path, tree).commit();
      EXPECT_EQ(loaded.children(*loaded.root()), tree.children(*tree.root()));
    }
  }
  EXPECT_THROW(ArtifactFile(path, "disk"), std::invalid_argument);
  EXPECT_THROW(ArtifactFile(dir / "missing", "ram"), std::invalid_argument);
}

TEST_F(ArtifactFileTest, FailedSerializationCleansStagingDirectory) {
  struct FailingArtifact {
    void serialize(pixie::BinaryWriter& writer) const {
      writer.write_u8(1);
      throw std::runtime_error("interrupted");
    }
  };
  EXPECT_THROW(pixie::io::StagedArtifact(dir / "partial", FailingArtifact{}),
               std::runtime_error);
  EXPECT_TRUE(std::filesystem::is_empty(dir));
}

TEST_F(ArtifactFileTest, PairFailureRestoresPreviousDestination) {
  using namespace pixie::io;
  const auto ids = pixie::StaticPermutation::identity(3);
  const auto path = dir / "ids", blocked = dir / "blocked";
  EXPECT_THROW(StagedArtifact(dir, ids), std::invalid_argument);
  EXPECT_THROW(StagedArtifact(dir / "missing" / "ids", ids), std::system_error);
  StagedArtifact second(blocked, ids);
  std::filesystem::create_directory(blocked);
  for (bool exists : {false, true}) {
    if (exists) {
      StagedArtifact(path, pixie::StaticPermutation::identity(7)).commit();
    }
    StagedArtifact first(path, ids);
    EXPECT_THROW(first.commit_pair(second), std::filesystem::filesystem_error);
    EXPECT_EQ(std::filesystem::exists(path), exists);
    if (exists) {
      EXPECT_EQ(ArtifactFile(path, "ram").permutation().size(), 7u);
    }
  }
}
}  // namespace
