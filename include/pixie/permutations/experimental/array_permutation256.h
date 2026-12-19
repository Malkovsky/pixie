#pragma once

#include <pixie/permutations/experimental/insert_only_permutation.h>

#if defined(__AVX512BW__) || defined(__AVX2__)
#include <immintrin.h>
#endif

#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <numeric>

namespace pixie::experimental {

namespace detail {

// Search the live prefix, returning count if the ID is absent.
inline std::size_t find_permutation_id_scalar(
    const std::array<std::uint8_t, 256>& ids,
    std::size_t count,
    std::uint8_t id) noexcept {
  return std::find(ids.begin(), ids.begin() + count, id) - ids.begin();
}

// The live prefix contains the queried ID exactly once. Full SIMD loads may
// include initialized padding, but the live occurrence always comes first.
inline std::size_t find_permutation_id_simd(
    const std::array<std::uint8_t, 256>& ids,
    std::size_t count,
    std::uint8_t id) noexcept {
#if defined(__AVX512F__) && defined(__AVX512BW__)
  const auto target = _mm512_set1_epi8(static_cast<char>(id));
  for (std::size_t i = 0; i < count; i += 64) {
    const auto values = _mm512_loadu_si512(ids.data() + i);
    const auto matches = _mm512_cmpeq_epi8_mask(values, target);
    if (matches) {
      return i + std::countr_zero(matches);
    }
  }
  return count;
#elif defined(__AVX2__)
  const auto target = _mm256_set1_epi8(static_cast<char>(id));
  for (std::size_t i = 0; i < count; i += 32) {
    const auto values =
        _mm256_loadu_si256(reinterpret_cast<const __m256i*>(ids.data() + i));
    const auto matches = static_cast<std::uint32_t>(
        _mm256_movemask_epi8(_mm256_cmpeq_epi8(values, target)));
    if (matches) {
      return i + std::countr_zero(matches);
    }
  }
  return count;
#else
  return find_permutation_id_scalar(ids, count, id);
#endif
}

}  // namespace detail

/**
 * @brief Insert-only permutation stored as a contiguous array of byte IDs.
 * @tparam SimdSearch Use SIMD for inverse lookup when supported.
 */
template <bool SimdSearch = false>
class ArrayPermutation256
    : public InsertOnlyPermutationBase<ArrayPermutation256<SimdSearch>,
                                       std::uint8_t> {
  using Base =
      InsertOnlyPermutationBase<ArrayPermutation256<SimdSearch>, std::uint8_t>;
  friend Base;

 public:
  using typename Base::Id;

  /** @brief Construct the identity permutation on [0, count), count <= 256. */
  explicit ArrayPermutation256(std::size_t count = 0) noexcept : size_(count) {
    assert(count <= ids_.size());
    std::iota(ids_.begin(), ids_.begin() + count, std::uint8_t{0});
  }

 private:
  std::size_t size_impl() const noexcept { return size_; }

  Id at_impl(std::size_t position) const noexcept {
    assert(position < size_);
    return Id{ids_[position]};
  }

  std::size_t position_of_impl(Id id) const noexcept {
    assert(id.value < size_);
    if constexpr (SimdSearch) {
      return detail::find_permutation_id_simd(ids_, size_, id.value);
    } else {
      return detail::find_permutation_id_scalar(ids_, size_, id.value);
    }
  }

  Id successor_impl(Id id) const noexcept {
    return at_impl(position_of_impl(id) + 1);
  }

  template <class Visitor>
  void for_each_impl(std::size_t first,
                     std::size_t last,
                     Visitor&& visitor) const {
    for (std::size_t position = first; position < last; ++position) {
      visitor(at_impl(position));
    }
  }

  Id insert_impl(std::size_t position) noexcept {
    assert(position <= size_ && size_ < ids_.size());
    const Id id{static_cast<std::uint8_t>(size_)};
    std::move_backward(ids_.begin() + position, ids_.begin() + size_,
                       ids_.begin() + size_ + 1);
    ids_[position] = id.value;
    ++size_;
    return id;
  }

 private:
  std::array<std::uint8_t, 256> ids_{};
  std::uint16_t size_;
};

}  // namespace pixie::experimental
