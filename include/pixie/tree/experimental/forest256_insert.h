#pragma once

#include <pixie/tree/detail/forest256_simd.h>

#include <cstddef>
#include <optional>
#include <stdexcept>

namespace pixie::tree::experimental::forest256_insert {

/**
 * @brief Insert a leaf into one LOUDS forest of at most 256 nodes.
 *
 * @param forest Encoded forest to update.
 * @param count Number of nodes; incremented after a successful insertion.
 * @param root_count Number of roots, unchanged by insertion.
 * @param parent Local BFS index of the new leaf's parent.
 * @param child_rank Zero-based position among the parent's children, from zero
 * through its current degree.
 * @return New leaf's local BFS index, or std::nullopt when the forest is full.
 * @throws std::logic_error Until the scalar implementation is added.
 *
 * A full forest must remain unchanged. After a successful insertion, existing
 * BFS indices may change. The caller must provide a valid forest and indices.
 */
[[nodiscard]] inline std::optional<std::size_t> insert_leaf_scalar(
    [[maybe_unused]] detail::forest256::LoudsForest256& forest,
    [[maybe_unused]] std::size_t& count,
    [[maybe_unused]] std::size_t root_count,
    [[maybe_unused]] std::size_t parent,
    [[maybe_unused]] std::size_t child_rank) {
  throw std::logic_error("forest256 leaf insertion is not implemented");
}

}  // namespace pixie::tree::experimental::forest256_insert
