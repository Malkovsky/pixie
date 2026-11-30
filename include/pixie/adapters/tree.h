#pragma once
#include <pixie/permutations/static_permutation.h>
#include <pixie/rmm/btree.h>
#include <pixie/tree/bp.h>
#include <pixie/tree/dfuds.h>
#include <pixie/tree/forest_cover.h>
#include <pixie/tree/louds.h>
#include <pixie/tree/ordered_adjacency.h>

#include <memory>
#include <optional>
#include <string_view>
#include <variant>

namespace pixie::adapters {
class RuntimeTree;
class RuntimeTraversalContext;
class RuntimeRootIndex;
enum class NavigationUse { kQueries, kSinglePass };

/// Optional external numbering shared by runtime views of an artifact.
class RuntimeNumbering {
 protected:
  std::shared_ptr<const StaticPermutation> permutation_;
  size_t native(size_t n) const {
    return permutation_ ? permutation_->inverse(n) : n;
  }
  size_t external(size_t n) const {
    return permutation_ ? (*permutation_)[n] : n;
  }
  std::optional<size_t> external(std::optional<size_t> n) const {
    return n ? std::optional(external(*n)) : std::nullopt;
  }
  std::vector<size_t> external(std::vector<size_t> nodes) const {
    if (permutation_) {
      for (auto& n : nodes) {
        n = (*permutation_)[n];
      }
    }
    return nodes;
  }
};

/// Runtime-selected immutable tree with optional source numbering.
class RuntimeTree : private RuntimeNumbering {
  friend class RuntimeTraversalContext;
  friend class RuntimeRootIndex;
  friend class RuntimeInspection;
  using BP = tree::BPTree<RmMBTree<>>;
  using DF = tree::DFUDSTree<RmMBTree<>>;
  using LO = tree::LoudsTree<>;
  using FC = tree::ForestCoverTree;
  template <class T>
  struct Model {
    std::shared_ptr<const void> backing;
    T tree;
    template <class Factory>
    Model(Factory make, std::shared_ptr<const void> owner)
        : backing(std::move(owner)), tree(make()) {}
  };
  template <class T>
  using Ptr = std::shared_ptr<Model<T>>;
  using Data = std::variant<Ptr<BP>,
                            Ptr<DF>,
                            Ptr<LO>,
                            Ptr<FC>,
                            Ptr<BP::TreeView>,
                            Ptr<DF::TreeView>,
                            Ptr<LO::TreeView>>;
  Data data_;
  std::string_view encoding_;
  template <class T, class F>
  static RuntimeTree make(std::string_view name,
                          F factory,
                          std::shared_ptr<const void> owner = {}) {
    return {std::make_shared<Model<T>>(factory, std::move(owner)), name};
  }
  RuntimeTree(Data data, std::string_view name)
      : data_(std::move(data)), encoding_(name) {}
  template <class F>
  decltype(auto) visit(F f) const {
    return std::visit([&](auto& p) { return f(*p); }, data_);
  }
  template <class F>
  decltype(auto) visit_ordered(F query) const {
    return visit([&](const auto& model) {
      using T = decltype(model.tree);
      if (permutation_) {
        return query(tree::OrderedTree<const T&, const StaticPermutation&>(
            model.tree, *permutation_));
      }
      return query(tree::OrderedTree<const T&>(model.tree));
    });
  }
  bool shares_model(const RuntimeTree& other) const noexcept {
    return data_ == other.data_;
  }
  size_t native_degree(size_t n) const {
    return visit([&](const auto& model) {
      return model.tree.degree(model.tree.find_by_number(n));
    });
  }
  std::optional<size_t> native_parent(size_t n) const {
    return visit([&](const auto& model) -> std::optional<size_t> {
      const auto& tree = model.tree;
      auto h = tree.find_by_number(n);
      if (h == tree.root()) {
        return {};
      }
      return tree.number(tree.parent(h));
    });
  }
  template <class T>
  static RuntimeTree restore(BinaryReader& r,
                             std::string_view name,
                             std::shared_ptr<const void> owner) {
    return make<T>(
        name,
        [&] { return T::deserialize(r, DeserializationValidation::kFull); },
        std::move(owner));
  }
  template <class T>
  static RuntimeTree load_kind(BinaryReader& r,
                               std::string_view name,
                               std::shared_ptr<const void> owner) {
    if (owner) {
      return restore<typename T::TreeView>(r, name, std::move(owner));
    }
    return restore<T>(r, name, {});
  }

 public:
  static RuntimeTree deserialize(BinaryReader& reader,
                                 std::shared_ptr<const void> owner = {}) {
    switch (inspect_artifact(reader).kind) {
      case ArtifactKind::kBPTree:
        return load_kind<BP>(reader, "bp", owner);
      case ArtifactKind::kDFUDSTree:
        return load_kind<DF>(reader, "dfuds", owner);
      case ArtifactKind::kLOUDSTree:
        return load_kind<LO>(reader, "louds", owner);
      case ArtifactKind::kForestCoverTree:
        return restore<FC>(reader, "fc", {});
      default:
        throw std::invalid_argument("expected a tree artifact");
    }
  }
  /** @brief Encode an ordered tree and return its native-to-source mapping.
   * @param source Validated adjacency in source order. Children retain their
   * sibling order in the encoded tree.
   * @param encoding Target encoding: "bp", "dfuds", "louds", or "fc".
   * @param ids Optional mapping from source adjacency ordinals to external
   * IDs, borrowed for this call. A null pointer uses the adjacency ordinals.
   * @param cache_bytes Traversal cache budget in bytes while computing the
   * mapping. Omit it to use the encoding's default.
   * @return A pair <tt>(tree, p)</tt>. The tree uses its native ordinals in
   * <tt>[0, tree.size())</tt>. For native node @c d corresponding to source
   * node @c s, <tt>p[d]</tt> equals <tt>(*ids)[s]</tt> when @p ids is
   * supplied and @c s otherwise. The permutation is returned separately.
   * Use with_permutation() to query a view by those source or external IDs.
   * @throws std::invalid_argument for an unknown encoding or a supplied
   * permutation whose size differs from the source node count.
   */
  static std::pair<RuntimeTree, StaticPermutation> build(
      const tree::OrderedAdjacency& source,
      std::string_view encoding,
      const StaticPermutation* ids = nullptr,
      std::optional<size_t> cache_bytes = {});
  /** @brief Re-encode this tree, preserving sibling order and node identity.
   * @param encoding Target encoding: "bp", "dfuds", "louds", or "fc".
   * @param cache_bytes Traversal cache budget in bytes for each encoding's
   * traversal. Omit it to use each encoding's default.
   * @return A pair <tt>(tree, p)</tt>. The returned tree uses its new native
   * ordinals. The separate permutation maps each new native ordinal to the ID
   * used to query this tree before conversion. If this tree has an attached
   * permutation @c old, a node with old native ordinal @c s and new native
   * ordinal @c d has <tt>p[d] == old[s]</tt>. Otherwise <tt>p[d] == s</tt>.
   * @throws std::invalid_argument for an unknown encoding.
   */
  std::pair<RuntimeTree, StaticPermutation> convert(
      std::string_view encoding,
      std::optional<size_t> cache_bytes = {}) const;
  RuntimeTraversalContext traversal_context(
      NavigationUse use = NavigationUse::kQueries,
      std::optional<size_t> cache_bytes = {},
      std::shared_ptr<const RuntimeRootIndex> index = {}) const;
  std::shared_ptr<const RuntimeRootIndex> root_navigation_index(
      size_t bytes = 32768) const;
  /// Share the native tree and expose the supplied native-to-source numbering.
  RuntimeTree with_permutation(
      std::shared_ptr<const StaticPermutation> p) const {
    if (p && p->size() != size()) {
      throw std::invalid_argument("permutation size differs from tree size");
    }
    auto result = *this;
    result.permutation_ = std::move(p);
    return result;
  }
  std::string_view encoding() const { return encoding_; }
  void serialize(BinaryWriter& w) const {
    visit([&](auto& m) { m.tree.serialize(w); });
  }
  size_t size() const noexcept {
    return visit([](auto& m) { return m.tree.size(); });
  }
  std::optional<size_t> root() const {
    if (!size()) {
      return {};
    }
    return visit_ordered([](const auto& t) { return t.root(); });
  }
  size_t degree(size_t n) const { return native_degree(native(n)); }
  size_t child(size_t n, size_t i) const {
    return visit_ordered([&](const auto& t) {
      auto view = t.navigate(n);
      if (i >= view.degree()) {
        throw std::out_of_range("child index outside node");
      }
      return view.child(i);
    });
  }
  std::optional<size_t> parent(size_t n) const {
    return external(native_parent(native(n)));
  }
  std::vector<size_t> children(size_t n) const {
    return visit_ordered([&](const auto& t) {
      std::vector<size_t> out;
      t.for_each_child(n, [&](size_t c) { out.push_back(c); });
      return out;
    });
  }
  std::vector<size_t> path(size_t a, size_t b) const {
    return visit([&](auto& m) {
      auto x = m.tree.find_by_number(native(a)),
           y = m.tree.find_by_number(native(b));
      std::vector<decltype(x)> path, scratch;
      if constexpr (std::is_same_v<std::decay_t<decltype(m.tree)>, FC>) {
        // A single path revisits units on successive parent steps. These two
        // slots live only for this call, one for each end of the path.
        tree::TreeTraversalContext<FC> reader(
            m.tree, 2 * tree::TreeTraversalContext<FC>::slot_bytes());
        reader.tree_path(x, y, path, scratch);
      } else {
        m.tree.tree_path(x, y, path, scratch);
      }
      std::vector<size_t> out;
      for (auto h : path) {
        out.push_back(external(m.tree.number(h)));
      }
      return out;
    });
  }
};
}  // namespace pixie::adapters
#include <pixie/adapters/detail/tree_navigation.h>

namespace pixie::adapters {
inline std::pair<RuntimeTree, StaticPermutation> RuntimeTree::build(
    const tree::OrderedAdjacency& source,
    std::string_view encoding,
    const StaticPermutation* ids,
    std::optional<size_t> cache_bytes) {
  if (ids && ids->size() != source.size()) {
    throw std::invalid_argument("permutation size differs from tree size");
  }
  auto tree = [&] {
    if (encoding == "bp") {
      return make<BP>("bp", [&] { return BP(source); });
    }
    if (encoding == "dfuds") {
      return make<DF>("dfuds", [&] { return DF(source); });
    }
    if (encoding == "louds") {
      return make<LO>("louds", [&] { return LO(source); });
    }
    if (encoding == "fc") {
      return make<FC>("fc", [&] { return FC(source); });
    }
    throw std::invalid_argument("unknown tree encoding");
  }();
  std::vector<uint64_t> forward(source.size());
  std::vector<std::pair<size_t, size_t>> pending;
  if (source.size()) {
    pending.emplace_back(source.root(), *tree.root());
  }
  auto context =
      tree.traversal_context(NavigationUse::kSinglePass, cache_bytes);
  while (!pending.empty()) {
    auto [s, d] = pending.back();
    pending.pop_back();
    forward[d] = ids ? (*ids)[s] : s;
    auto children = context.children(d);
    for (size_t i = 0; i < children.size(); ++i) {
      pending.emplace_back(source.children(s)[i], children[i]);
    }
  }
  return {std::move(tree), StaticPermutation(forward)};
}
inline std::pair<RuntimeTree, StaticPermutation> RuntimeTree::convert(
    std::string_view encoding,
    std::optional<size_t> cache_bytes) const {
  tree::OrderedAdjacency::Rows rows(size());
  {
    auto context = with_permutation({}).traversal_context(
        NavigationUse::kSinglePass, cache_bytes);
    for (size_t i = 0; i < size(); ++i) {
      rows[i] = context.children(i);
    }
  }
  return build(tree::OrderedAdjacency(std::move(rows)), encoding,
               permutation_.get(), cache_bytes);
}

}  // namespace pixie::adapters
