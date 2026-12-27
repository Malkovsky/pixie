#pragma once

namespace pixie {
/**
 * @brief Immutable partial function from values of type `K`
 * to multisets values of type `V`
 */
template <typename K, typename V, typename Impl>
class MapBase {
 public:
  /** @brief number of entries */
  std::size_t size() const noexcept { return derived().size_impl(); }

  /** @brief capacity for total number of entries without
   * new allocations
   */
  std::size_t capacity() const noexcept { return derived().capacity_impl(); }

  /** @brief if `key` is present in the domain, return  `true`
   * put value that `key` is mapped to under `value` pointer.
   * If `key` is not present, return `false`
   */
  bool get(const K& key, V* value) const noexcept {
    return derived().get_impl(key, value);
  }

 private:
  const Impl& derived() const noexcept {
    return static_cast<const Impl&>(*this);
  }
};

/**
 * @brief Mutable partial function from values of type `K`
 * to values of type `V`
 */
template <typename K, typename V, typename Impl>
class MutableMapBase : public MapBase<K, V, Impl> {
 public:
  /** @brief insert mapping `key` -> `value` if `key` was present not in the
   * domain, unspecified otherwise
   */
  void put_unchecked(K key, V value) noexcept {
    derived_mut().put_unchecked_impl(key, value);
  }

  /** @brief insert mapping `key` -> `value` if `key` was present not in the
   * domain, otherwise overwrite value, mapped to `key`, with `value`
   */
  void put(K key, V value) noexcept { derived_mut().put_impl(key, value); }

  /** @brief overwrite value, which `key` is mapped to, with `value`
   * if `key`, and return `true`, if `key` is present in the domain,
   * return `false` otherwise
   */
  bool update(K key, V value) noexcept {
    return derived_mut().update_impl(key, value);
  }

  /** @brief erase value, mapped to `key`, and return `true`,
   * if `key` is present in the domain, return `false` otherwise
   */
  bool erase(K key) noexcept { return derived_mut().erase_impl(key); }

 private:
  Impl& derived_mut() noexcept { return static_cast<Impl&>(*this); }
};
}  // namespace pixie
