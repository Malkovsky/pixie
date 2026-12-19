#pragma once

#include <cstddef>
#include <cstdint>
#include <span>

namespace pixie::decision_tree {

/// Numerical split on a zero-based feature. Left means <=, or < when strict.
/// NaN inputs use nan_right instead. Children are split indices or ~leaf_id.
/// Split 0 is the root. An empty table represents a single leaf. For n splits,
/// every split and every leaf in [0,n] must occur exactly once in the tree.
template <class T>
struct Split {
  std::uint32_t feature;
  T threshold;
  std::int32_t left;
  std::int32_t right;
  bool strict = false;
  bool nan_right = false;
};

/// Immutable numerical tree. Implementations own their representation, not
/// leaf payloads. An optional construction output maps local IDs to input IDs.
template <class Derived, class T>
class DecisionTreeBase {
 public:
  using value_type = T;

  /// evaluate_impl(row) returns a local ID in [0,leaf_count()). It borrows
  /// row only for this call and throws invalid_argument for a short dense row.
  [[nodiscard]] std::uint32_t evaluate(std::span<const T> row) const {
    return static_cast<const Derived&>(*this).evaluate_impl(row);
  }

  /// leaf_count_impl() returns the number of leaves, including a constant root.
  [[nodiscard]] std::size_t leaf_count() const noexcept {
    return static_cast<const Derived&>(*this).leaf_count_impl();
  }

  /// size_bytes_impl() reports owned buffer capacity, excluding the object,
  /// allocator overhead, temporary construction storage and caller payloads.
  [[nodiscard]] std::size_t size_bytes() const noexcept {
    return static_cast<const Derived&>(*this).size_bytes_impl();
  }

 protected:
  DecisionTreeBase() = default;
  ~DecisionTreeBase() = default;
};

}  // namespace pixie::decision_tree
