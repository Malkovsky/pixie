#pragma once

#include <pixie/map.h>
#include <pixie/map/tpht/tpht.h>

namespace pixie {
template <bool Fixed, bool Flattened>
class Tpht : public MutableMapBase<uint64_t, uint64_t, Tpht<Fixed, Flattened>> {
 public:
  Tpht(std::size_t capacity) {
    if constexpr (Flattened) {
      if constexpr (Fixed) {
        inner = flatten_tpht64_fixed_create(capacity, sizeof(uint64_t));
      } else {
        inner = flatten_tpht64_resizable_create(capacity, sizeof(uint64_t));
      }
    } else {
      if constexpr (Fixed) {
        inner = chained_tpht64_fixed_create(capacity, sizeof(uint64_t));
      } else {
        inner = chained_tpht64_resizable_create(capacity, sizeof(uint64_t));
      }
    }
  }

  Tpht(const Tpht<Fixed, Flattened>& other) = delete;

  Tpht operator=(const Tpht<Fixed, Flattened>& other) = delete;

  Tpht(Tpht<Fixed, Flattened>&& other): inner(other.inner) { 
    other.inner = nullptr;
  }

  void operator=(Tpht<Fixed, Flattened>&& other) { swap(*this, other); }

  Tpht() : Tpht(8) {}

  ~Tpht() {
    if (!this->inner) {
      return;
    }
    if constexpr (Flattened) {
      flatten_tpht64_destroy(inner);
    } else {
      chained_tpht64_destroy(inner);
    }
  }

  std::size_t size_impl() const {
    if constexpr (Flattened) {
      return flatten_tpht64_size(inner);
    } else {
      return chained_tpht64_size(inner);
    }
  }

  std::size_t capacity_impl() const {
    if constexpr (Flattened) {
      return flatten_tpht64_capacity(inner);
    } else {
      return chained_tpht64_capacity(inner);
    }
  }

  bool get_impl(const uint64_t& key, uint64_t* value) const noexcept {
    if constexpr (Flattened) {
      return flatten_tpht64_get(inner, key, value) == tpht_status::TPHT_OK;
    } else {
      return chained_tpht64_get(inner, key, value) == tpht_status::TPHT_OK;
    }
  }

  void put_unchecked_impl(uint64_t key, uint64_t value) noexcept {
    if constexpr (Flattened) {
      flatten_tpht64_insert(inner, key, value);
    } else {
      chained_tpht64_insert(inner, key, value);
    }
  }

  void put_impl(uint64_t key, uint64_t value) noexcept {
    if constexpr (Flattened) {
      flatten_tpht64_put(inner, key, value);
    } else {
      chained_tpht64_put(inner, key, value);
    }
  }

  bool update_impl(uint64_t key, uint64_t value) noexcept {
    if constexpr (Flattened) {
      return flatten_tpht64_update(inner, key, value) == tpht_status::TPHT_OK;
    } else {
      return chained_tpht64_update(inner, key, value) == tpht_status::TPHT_OK;
    }
  }

  bool erase_impl(uint64_t key) noexcept {
    if constexpr (Flattened) {
      return flatten_tpht64_remove(inner, key) == tpht_status::TPHT_OK;
    } else {
      return chained_tpht64_remove(inner, key) == tpht_status::TPHT_OK;
    }
  }

  friend void swap(Tpht<Fixed, Flattened>& left,
                   Tpht<Fixed, Flattened>& right) {
    std::swap(left.inner, right.inner);
  }

 private:
  using inner_t =
      std::conditional_t<Flattened, flatten_tpht64_t, chained_tpht64_t>;
  inner_t* inner;
};
}  // namespace pixie
