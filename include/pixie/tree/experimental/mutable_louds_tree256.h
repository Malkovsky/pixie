#pragma once

#include <pixie/tree.h>
#include <pixie/tree/detail/forest256_simd.h>
#include <pixie/tree/experimental/forest256_insert.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>

namespace pixie::tree {

namespace experimental {
class MutableLoudsTree256;
}

namespace detail {

/**
 * @brief Navigation view caching the current node's decoded row.
 * @details The tree must outlive the view and stay unchanged while it is used.
 * A successful insertion invalidates existing views.
 */
class MutableLoudsTree256NodeView {
  friend class experimental::MutableLoudsTree256;
  using Node = std::size_t;

 public:
  /** @brief Return the current BFS index. */
  Node node() const { return node_; }

  /** @brief Return the current node's zero-based BFS number. */
  std::size_t number() const { return node_; }

  /** @brief Bind to a valid node in the same tree. */
  void reset(Node node);

  /** @brief Test whether the current node is the root. */
  bool is_root() const { return node_ == 0; }

  /** @brief Test whether the current node has no children. */
  bool is_leaf() const { return degree_ == 0; }

  /** @brief Return the number of children of the current node. */
  std::size_t degree() const { return degree_; }

  /** @brief Return child @p rank, requiring rank in [0, degree()). */
  Node child(std::size_t rank) const {
    if (rank >= degree_) {
      throw std::out_of_range("MutableLoudsTree256: child rank out of range");
    }
    return first_child_ + rank;
  }

  /** @brief Return the first child, throwing std::out_of_range for a leaf. */
  Node first_child() const { return child(0); }

  /** @brief Return the parent, or the root itself for the root. */
  Node parent() const { return parent_; }

  /** @brief Test for the last sibling, requiring a non-root node. */
  bool is_last_child() const { return last_child_; }

  /** @brief Return the next sibling, requiring a non-root, non-last child. */
  Node next_sibling() const {
    if (last_child_) {
      throw std::out_of_range("MutableLoudsTree256: no next sibling");
    }
    return node_ + 1;
  }

  /** @brief Visit the children in order with TreeBase traversal semantics. */
  template <class Visitor>
  void for_each_child(Visitor&& visitor) const {
    // The callback may reset this view. Keep the original child range.
    const auto first = first_child_;
    const auto end = first + degree_;
    for (auto child = first; child < end; ++child) {
      visitor(Node{child});
    }
  }

 private:
  MutableLoudsTree256NodeView(const experimental::MutableLoudsTree256& tree,
                              std::uint8_t node,
                              const forest256::LevelCsr256& decoded)
      : tree_(&tree),
        node_(node),
        degree_(decoded.degree(node)),
        first_child_(degree_ ? decoded.first_child(node) : 0),
        parent_(node == 0 ? 0 : decoded.parent_of(node)),
        last_child_(node == 0 || decoded.is_last_child(node)) {}

 private:
  const experimental::MutableLoudsTree256* tree_;
  Node node_;
  std::size_t degree_;
  Node first_child_;
  Node parent_;
  bool last_child_;
};

}  // namespace detail

/** @brief Describe the node handle and navigation view of the bounded tree. */
template <>
struct TreeTraits<experimental::MutableLoudsTree256> {
  using Node = std::size_t;
  using NodeView = detail::MutableLoudsTree256NodeView;
};

namespace experimental {

/**
 * @brief An owning, mutable LOUDS tree with one root and up to 256 nodes.
 * @details Handles and numbers are zero-based BFS indices in the current
 * topology. Successful insertions invalidate navigation and path views. See
 * try_insert_leaf() for the effect on previously obtained indices.
 */
class MutableLoudsTree256 : public TreeBase<MutableLoudsTree256> {
  friend class TreeBase<MutableLoudsTree256>;

 public:
  /** @brief A zero-based BFS position in the current tree. */
  using NodeIndex = Node;

  /** @brief Construct a tree consisting of a single root. */
  MutableLoudsTree256()
      : MutableLoudsTree256(std::array<std::uint16_t, 1>{0}) {}

  /**
   * @brief Build an owning tree from its node degrees in BFS order.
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
   * @param parent Current BFS index of the parent in [0, size()).
   * @param child_rank Zero-based insertion position, from zero through
   * degree(parent) inclusive. The upper endpoint appends the leaf.
   * @return The new leaf's BFS index, or std::nullopt if the tree is full or
   * an argument is out of range. Failure leaves the tree unchanged.
   * @details If the new leaf has index k, use i + 1 to refer to the previous
   * node at index i >= k. Earlier indices, including the parent's, keep
   * identifying the same nodes. Success invalidates all existing navigation
   * and path views, including views of earlier nodes.
   */
  [[nodiscard]] std::optional<Node> try_insert_leaf(
      Node parent,
      std::size_t child_rank) noexcept {
    return forest256_insert::insert_leaf_select0(forest_, count_, parent,
                                                 child_rank);
  }

 private:
  // TreeBase implementation.
  Node root_impl() const noexcept { return 0; }
  std::size_t size_impl() const noexcept { return count_; }

  std::size_t number_impl(Node node) const { return checked_index(node); }
  Node find_by_number_impl(std::size_t number) const noexcept { return number; }
  std::size_t path_key_impl(Node node) const { return number_impl(node); }

  bool is_root_impl(Node node) const { return checked_index(node) == 0; }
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
    const auto index = checked_index(node);
    detail::forest256::LevelCsr256 decoded;
    detail::forest256::unpack_louds(forest_, decoded, count_);
    return NodeView(*this, index, decoded);
  }

  // Internal helpers.
  explicit MutableLoudsTree256(std::span<const std::uint16_t> degrees)
      : forest_(detail::forest256::encode_louds_forest256(1, degrees)),
        count_(degrees.size()) {}

  std::uint8_t checked_index(Node node) const {
    if (node >= count_) {
      throw std::out_of_range("MutableLoudsTree256: node index out of range");
    }
    return static_cast<std::uint8_t>(node);
  }

 private:
  detail::forest256::LoudsForest256 forest_;
  std::size_t count_;
};

}  // namespace experimental

inline void detail::MutableLoudsTree256NodeView::reset(Node node) {
  *this = tree_->navigate(node);
}

}  // namespace pixie::tree
