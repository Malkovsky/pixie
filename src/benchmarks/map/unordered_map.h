#pragma once

#include <pixie/map.h>

#include <unordered_map>

namespace pixie {
template <typename K, typename V>
class UnorderedMap : public MutableMapBase<K, V, UnorderedMap<K, V>> {
 public:
  std::size_t size_impl() const { return inner.size(); }

  std::size_t capacity_impl() const { return inner.capacity(); }

  bool get_impl(const K& key, V* value) const noexcept {
    auto it = inner.find(key);
    if (it == inner.end()) {
      return false;
    } else {
      *value = it->second;
      return true;
    }
  }

  void put_unchecked_impl(K key, V value) noexcept {
    inner.insert({key, value});
  }

  void put_impl(K key, V value) noexcept {
    auto [it, put] = inner.insert({key, value});
    if (!put) {
      it->second = value;
    }
  }

  bool update_impl(K key, V value) noexcept {
    auto it = inner.find(key);
    if (it == inner.end()) {
      return false;
    } else {
      it->second = value;
      return true;
    }
  }

  bool erase_impl(K key) noexcept {
    auto it = inner.find(key);
    if (it == inner.end()) {
      return false;
    }
    inner.erase(it);
    return true;
  }

  UnorderedMap() : inner() {}

  UnorderedMap(std::size_t cap) : inner(cap) {}

 private:
  std::unordered_map<K, V> inner;
};
}  // namespace pixie
