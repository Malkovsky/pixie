#pragma once
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace pixie::tree {
/// Ordered input with dense, caller-defined node numbers.
class OrderedAdjacency {
 public:
  using Rows = std::vector<std::vector<size_t>>;
  explicit OrderedAdjacency(Rows rows)
      : rows_(std::move(rows)), next_(size(), size()) {
    std::vector<bool> has_parent(size());
    for (const auto& children : rows_) {
      size_t previous = size();
      for (auto child : children) {
        if (child >= size()) {
          throw std::invalid_argument("child ID outside tree");
        }
        if (has_parent[child]) {
          throw std::invalid_argument("node has multiple incoming edges");
        }
        has_parent[child] = true;
        if (previous != size()) {
          next_[previous] = child;
        }
        previous = child;
      }
    }
    if (!size()) {
      return;
    }
    root_ = size();
    for (size_t i = 0; i < size(); ++i) {
      if (!has_parent[i]) {
        if (root_ != size()) {
          throw std::invalid_argument("tree has multiple roots");
        }
        root_ = i;
      }
    }
    if (root_ == size()) {
      throw std::invalid_argument("tree has no root");
    }
    size_t visited = 0;
    std::vector<size_t> pending{root_};
    while (!pending.empty()) {
      auto id = pending.back();
      pending.pop_back();
      ++visited;
      pending.insert(pending.end(), rows_[id].begin(), rows_[id].end());
    }
    if (visited != size()) {
      throw std::invalid_argument("tree contains a disconnected cycle");
    }
  }
  static OrderedAdjacency from_parents(const std::vector<size_t>& parents) {
    Rows rows(parents.size() + 1);
    for (size_t i = 0; i < parents.size(); ++i) {
      if (parents[i] >= rows.size()) {
        throw std::invalid_argument("parent ID outside tree");
      }
      rows[parents[i]].push_back(i);
    }
    return OrderedAdjacency(std::move(rows));
  }
  static OrderedAdjacency from_edges(
      const std::vector<std::pair<size_t, size_t>>& edges) {
    Rows rows(edges.size() + 1);
    for (auto [p, c] : edges) {
      if (p >= rows.size()) {
        throw std::invalid_argument("parent ID outside tree");
      }
      rows[p].push_back(c);
    }
    return OrderedAdjacency(std::move(rows));
  }
  size_t size() const noexcept { return rows_.size(); }
  size_t root() const { return root_; }
  size_t degree(size_t n) const { return rows_.at(n).size(); }
  size_t first_child(size_t n) const { return rows_.at(n).at(0); }
  size_t next_sibling(size_t n) const { return next_.at(n); }
  const auto& children(size_t n) const { return rows_.at(n); }

 private:
  Rows rows_;
  std::vector<size_t> next_;
  size_t root_ = 0;
};
}  // namespace pixie::tree
