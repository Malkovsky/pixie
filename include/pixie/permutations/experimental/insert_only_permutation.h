#pragma once

#include <cstddef>
#include <type_traits>

namespace pixie::experimental {

/**
 * @brief CRTP contract for a permutation with insertion of successive IDs.
 * @details A position is a zero-based rank in the current order. An ID is
 * the stable value at that position. Existing IDs and their relative order
 * survive insertions. Implementations support identity construction from a
 * count and expose size_impl(), at_impl(), position_of_impl(),
 * successor_impl(), and insert_impl() with the facade's semantics below.
 * Private extension points grant friendship to this base. The primitive
 * operations require valid inputs and are noexcept. The concrete type defines
 * capacity.
 * @tparam Impl Concrete implementation.
 * @tparam Index Unsigned integer type for IDs, independent of the count type.
 */
template <class Impl, class Index>
class InsertOnlyPermutationBase {
  static_assert(std::is_integral_v<Index> && std::is_unsigned_v<Index> &&
                !std::is_same_v<Index, bool>);

 public:
  /** @brief Stable identifier assigned at identity construction or insertion.
   */
  struct Id {
    Index value;

    bool operator==(const Id&) const = default;
  };

  /** @brief Return the number of assigned IDs via size_impl(). */
  std::size_t size() const noexcept { return impl().size_impl(); }

  /**
   * @brief Return the stable ID at zero-based @p position via at_impl().
   * @pre position < size(); behavior is undefined outside that range.
   */
  Id at(std::size_t position) const noexcept {
    return impl().at_impl(position);
  }

  /**
   * @brief Return the current zero-based position of @p id via
   * position_of_impl().
   * @pre id.value < size(); behavior is undefined for an unassigned ID.
   */
  std::size_t position_of(Id id) const noexcept {
    return impl().position_of_impl(id);
  }

  /**
   * @brief Return the next ID in permutation order via successor_impl().
   * @pre id is assigned and has a successor; behavior is undefined otherwise.
   */
  Id successor(Id id) const noexcept { return impl().successor_impl(id); }

  /**
   * @brief Visit the IDs in the zero-based half-open range [first, last).
   * @details Resolve the first position once via at(), then advance using
   * successor(). An empty range invokes no callbacks. Each ID is passed by
   * value in permutation order. Exceptions from the visitor propagate.
   * @pre first <= last <= size(); behavior is undefined outside that range.
   * The visitor must keep the permutation alive and unchanged during traversal.
   */
  template <class Visitor>
  void for_each(std::size_t first, std::size_t last, Visitor&& visitor) const {
    if (first == last) {
      return;
    }

    auto id = at(first);
    visitor(Id{id});
    for (std::size_t position = first + 1; position < last; ++position) {
      id = successor(id);
      visitor(Id{id});
    }
  }

  /**
   * @brief Insert the next ID at zero-based @p position via insert_impl().
   * @return The new ID, whose value equals the size before insertion.
   * @details Existing entries at or after position move right by one.
   * @pre position <= size() and size() is below the implementation's capacity;
   * behavior is undefined if either condition is violated.
   */
  Id insert(std::size_t position) noexcept {
    return impl().insert_impl(position);
  }

 private:
  Impl& impl() noexcept { return static_cast<Impl&>(*this); }
  const Impl& impl() const noexcept { return static_cast<const Impl&>(*this); }
};

}  // namespace pixie::experimental
