#pragma once

#include <pixie/permutations/experimental/array_permutation256.h>
#include <pixie/permutations/experimental/insert_only_permutation.h>
#include <pixie/tree.h>
#include <pixie/tree/detail/forest256_simd.h>
#include <pixie/tree/experimental/forest256_insert.h>

#include <array>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>

namespace pixie::tree {

namespace experimental {
template <class Permutation = pixie::experimental::ArrayPermutation256<true>>
class MutableLoudsTree256;
}

namespace detail {

/**
 * @brief Navigation view caching the current node's decoded row.
 * @details The tree must outlive the view and stay unchanged while it is used.
 * A successful insertion invalidates existing views.
 */
template <class Permutation>
class MutableLoudsTree256NodeView {
  friend class experimental::MutableLoudsTree256<Permutation>;

  // A distinct one-byte ID keeps stable handles separate from BFS indices.
  using Node = typename Permutation::Id;

 public:
  /** @brief Return the stable ID of the current node. */
  Node node() const { return node_; }

  /** @brief Return the stable zero-based node number. */
  std::size_t number() const { return node_.value; }

  /** @brief Bind to a valid node in the same tree. */
  void reset(Node node);

  /** @brief Test whether the current node is the root. */
  bool is_root() const { return node_.value == 0; }

  /** @brief Test whether the current node has no children. */
  bool is_leaf() const { return degree_ == 0; }

  /** @brief Return the number of children of the current node. */
  std::size_t degree() const { return degree_; }

  /** @brief Return child @p rank, requiring rank in [0, degree()). */
  Node child(std::size_t rank) const {
    if (rank >= degree_) {
      throw std::out_of_range("MutableLoudsTree256: child rank out of range");
    }
    return order().at(first_child_ + rank);
  }

  /** @brief Return the first child, throwing std::out_of_range for a leaf. */
  Node first_child() const { return child(0); }

  /** @brief Return the parent, or the root itself for the root. */
  Node parent() const { return order().at(parent_); }

  /** @brief Test for the last sibling, requiring a non-root node. */
  bool is_last_child() const { return last_child_; }

  /** @brief Return the next sibling, requiring a non-root, non-last child. */
  Node next_sibling() const {
    if (last_child_) {
      throw std::out_of_range("MutableLoudsTree256: no next sibling");
    }
    return order().successor(node_);
  }

  /** @brief Visit the children in order with TreeBase traversal semantics. */
  template <class Visitor>
  void for_each_child(Visitor&& visitor) const {
    if (degree_ == 0) {
      return;
    }

    // A callback may reset this view. Keep the original range and follow
    // consecutive BFS links even when the children span several blocks.
    const auto& ids = order();
    const auto count = degree_;
    auto child = first_child();
    visitor(Node{child});
    for (std::size_t i = 1; i < count; ++i) {
      child = ids.successor(child);
      visitor(Node{child});
    }
  }

 private:
  MutableLoudsTree256NodeView(
      const experimental::MutableLoudsTree256<Permutation>& tree,
      Node node,
      std::uint8_t index,
      const forest256::LevelCsr256& decoded)
      : tree_(&tree),
        node_(node),
        degree_(static_cast<std::uint8_t>(decoded.degree(index))),
        first_child_(degree_ ? decoded.first_child(index) : 0),
        parent_(index == 0 ? 0 : decoded.parent_of(index)),
        last_child_(index == 0 || decoded.is_last_child(index)) {}

  const Permutation& order() const noexcept;

  const experimental::MutableLoudsTree256<Permutation>* tree_;
  Node node_;
  std::uint8_t degree_;
  std::uint8_t first_child_;
  std::uint8_t parent_;
  bool last_child_;
};

}  // namespace detail

/** @brief Describe the node handle and navigation view of the bounded tree. */
template <class Permutation>
struct TreeTraits<experimental::MutableLoudsTree256<Permutation>> {
  using Node = typename Permutation::Id;
  using NodeView = detail::MutableLoudsTree256NodeView<Permutation>;
};

namespace experimental {

/**
 * @brief An owning, mutable LOUDS tree with one root and up to 256 nodes.
 * @details Nodes and their numbers remain valid across leaf insertions in
 * the same tree. Successful insertions invalidate navigation and path views.
 * Obtain a fresh view with navigate() using the saved node ID.
 * @tparam Permutation Concrete InsertOnlyPermutationBase implementation with
 * byte-sized IDs and capacity for all 256 IDs. The default uses a contiguous
 * array with SIMD inverse lookup when supported.
 */
template <class Permutation>
class MutableLoudsTree256 : public TreeBase<MutableLoudsTree256<Permutation>> {
  static_assert(std::derived_from<
                Permutation,
                pixie::experimental::InsertOnlyPermutationBase<Permutation,
                                                               std::uint8_t>>);
  using Base = TreeBase<MutableLoudsTree256<Permutation>>;
  friend Base;
  friend class detail::MutableLoudsTree256NodeView<Permutation>;

 public:
  using typename Base::Node;
  using typename Base::NodeView;

  /** @brief A stable ID local to this tree. The root has ID zero. */
  using NodeId = Node;

  /** @brief Construct a tree consisting of a single root. */
  MutableLoudsTree256()
      : MutableLoudsTree256(std::array<std::uint16_t, 1>{0}) {}

  /**
   * @brief Build an owning tree from its node degrees in BFS order.
   * @details Initial IDs follow BFS order. Later IDs follow insertion order.
   * @param degrees One child count per node, starting at the root. The view
   * must contain between 1 and 256 entries and is only read during this call.
   * @throws std::invalid_argument If the degrees do not describe a single
   * rooted tree of the supported size.
   */
  static MutableLoudsTree256 from_bfs_degrees(
      std::span<const std::uint16_t> degrees) {
    return MutableLoudsTree256(degrees);
  }

  /**
   * @brief Insert a leaf at the given child position.
   * @param parent Stable ID of the parent in this tree.
   * @param child_rank Zero-based insertion position, from zero through
   * degree(parent) inclusive. The upper endpoint appends the leaf.
   * @return The new leaf's ID, or std::nullopt if the tree is full or an
   * argument is out of range. Failure preserves the tree and its views.
   * @details Success assigns the old size as the new ID. All existing IDs
   * keep their meaning. Recreate any navigation and path views after an edit.
   */
  [[nodiscard]] std::optional<Node> try_insert_leaf(
      Node parent,
      std::size_t child_rank) noexcept {
    auto count = order_.size();
    if (parent.value >= count) {
      return std::nullopt;
    }

    const auto position = forest256_insert::insert_leaf_select0(
        forest_, count, order_.position_of(parent), child_rank);

    if (!position) {
      return std::nullopt;
    }

    // The kernel checked capacity and returned a valid insertion position.
    // Updating the inline permutation cannot fail after the topology changed.
    return order_.insert(*position);
  }

 private:
  // TreeBase implementation.
  Node root_impl() const noexcept { return Node{0}; }
  std::size_t size_impl() const noexcept { return order_.size(); }

  std::size_t number_impl(Node node) const {
    check_node(node);
    return node.value;
  }

  Node find_by_number_impl(std::size_t number) const noexcept {
    return Node{static_cast<std::uint8_t>(number)};
  }

  // Initial BFS numbering and leaf insertions both put parents before children.
  std::size_t path_key_impl(Node node) const { return number_impl(node); }

  bool is_root_impl(Node node) const { return number_impl(node) == 0; }
  bool is_leaf_impl(Node node) const { return navigate_impl(node).is_leaf(); }
  std::size_t degree_impl(Node node) const {
    return navigate_impl(node).degree();
  }

  Node child_impl(Node node, std::size_t rank) const {
    return navigate_impl(node).child(rank);
  }
  Node first_child_impl(Node node) const {
    return navigate_impl(node).first_child();
  }
  Node parent_impl(Node node) const { return navigate_impl(node).parent(); }
  bool is_last_child_impl(Node node) const {
    return navigate_impl(node).is_last_child();
  }
  Node next_sibling_impl(Node node) const {
    return navigate_impl(node).next_sibling();
  }

  template <class Visitor>
  void for_each_child_impl(Node node, Visitor&& visitor) const {
    navigate_impl(node).for_each_child(std::forward<Visitor>(visitor));
  }

  NodeView navigate_impl(Node node) const {
    check_node(node);
    const auto index = static_cast<std::uint8_t>(order_.position_of(node));
    detail::forest256::LevelCsr256 decoded;
    detail::forest256::unpack_louds(forest_, decoded, this->size());
    return NodeView(*this, node, index, decoded);
  }

  // Internal helpers.
  explicit MutableLoudsTree256(std::span<const std::uint16_t> degrees)
      : forest_(detail::forest256::encode_louds_forest256(1, degrees)),
        order_(degrees.size()) {}

  void check_node(Node node) const {
    if (node.value >= this->size()) {
      throw std::out_of_range("MutableLoudsTree256: node ID out of range");
    }
  }

  detail::forest256::LoudsForest256 forest_;
  Permutation order_;
};

}  // namespace experimental

template <class Permutation>
inline const Permutation&
detail::MutableLoudsTree256NodeView<Permutation>::order() const noexcept {
  return tree_->order_;
}

template <class Permutation>
inline void detail::MutableLoudsTree256NodeView<Permutation>::reset(Node node) {
  *this = tree_->navigate(node);
}

}  // namespace pixie::tree
