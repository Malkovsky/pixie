#pragma once

#include <pixie/tree/detail/forest256_simd.h>
#include <pixie/tree/experimental/forest256_insert.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>

namespace pixie::tree::experimental {

/**
 * @brief An owning, mutable LOUDS tree with one root and up to 256 nodes.
 * @details Node indices are zero-based BFS positions in the current tree.
 */
class MutableLoudsForest256 {
 public:
  /** @brief A zero-based BFS position in the current tree. */
  using NodeIndex = std::size_t;

  /** @brief Construct a tree consisting of a single root. */
  MutableLoudsForest256()
      : forest_(detail::forest256::encode_louds_forest256(
            1,
            std::array<std::uint16_t, 1>{0})) {}

  /** @brief Return the root index, which is always zero. */
  NodeIndex root() const noexcept { return 0; }

  /** @brief Return the current number of nodes, including the root. */
  std::size_t size() const noexcept { return count_; }

  /**
   * @brief Return the number of children of @p node.
   * @param node Current BFS index in [0, size()).
   * @throws std::out_of_range If @p node is out of range.
   */
  std::size_t degree(NodeIndex node) const {
    const auto index = checked_index(node);
    return decode().degree(index);
  }

  /**
   * @brief Return the current BFS index of a child.
   * @param parent Current BFS index of the parent in [0, size()).
   * @param child_rank Zero-based child rank in [0, degree(parent)).
   * @throws std::out_of_range If @p parent or @p child_rank is out of range.
   */
  NodeIndex child(NodeIndex parent, std::size_t child_rank) const {
    const auto index = checked_index(parent);
    const auto decoded = decode();
    if (child_rank >= decoded.degree(index)) {
      throw std::out_of_range("MutableLoudsForest256: child rank out of range");
    }
    return decoded.child(index, child_rank);
  }

  /**
   * @brief Return the current BFS index of the parent of @p node.
   * @param node Current BFS index in [0, size()).
   * @return The parent index, or std::nullopt for the root.
   * @throws std::out_of_range If @p node is out of range.
   */
  std::optional<NodeIndex> parent(NodeIndex node) const {
    const auto index = checked_index(node);
    const auto parent_index = decode().parent_of(index);
    if (parent_index == detail::forest256::kNoParent) {
      return std::nullopt;
    }
    return parent_index;
  }

  /**
   * @brief Insert a leaf at the given child position.
   * @param parent Current BFS index of the parent in [0, size()).
   * @param child_rank Zero-based insertion position, from zero through
   * degree(parent) inclusive. The upper endpoint appends the leaf.
   * @return The new leaf's BFS index, or std::nullopt if the tree is full or
   * an argument is out of range. Failure leaves the tree unchanged.
   * @details If the new leaf has index k, each old index i >= k increases by
   * one for this edit. Earlier indices, including the parent's, stay valid.
   */
  [[nodiscard]] std::optional<NodeIndex> try_insert_leaf(
      NodeIndex parent,
      std::size_t child_rank) noexcept {
    return forest256_insert::insert_leaf_select0(forest_, count_, parent,
                                                 child_rank);
  }

 private:
  std::uint8_t checked_index(NodeIndex node) const {
    if (node >= count_) {
      throw std::out_of_range("MutableLoudsForest256: node index out of range");
    }
    return static_cast<std::uint8_t>(node);
  }

  detail::forest256::LevelCsr256 decode() const noexcept {
    detail::forest256::LevelCsr256 decoded;
    detail::forest256::unpack_louds(forest_, decoded, count_);
    return decoded;
  }

 private:
  detail::forest256::LoudsForest256 forest_;
  std::size_t count_ = 1;
};

}  // namespace pixie::tree::experimental
