#pragma once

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

namespace pixie::tree::detail {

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

/**
 * @brief Insert-only permutation stored as a contiguous array of byte IDs.
 * @tparam SimdSearch Use SIMD for inverse lookup when supported.
 */
template <bool SimdSearch = false>
class ArrayPermutation256 {
 public:
  /** @brief Stable identifier assigned in insertion order. */
  struct Id {
    std::uint8_t value;

    bool operator==(const Id&) const = default;
  };

  /** @brief Construct the identity permutation on [0, count), count <= 256. */
  explicit ArrayPermutation256(std::size_t count = 0) noexcept : size_(count) {
    assert(count <= ids_.size());
    std::iota(ids_.begin(), ids_.begin() + count, std::uint8_t{0});
  }

  /** @brief Return the number of assigned IDs. */
  std::size_t size() const noexcept { return size_; }

  /** @brief Return the ID at zero-based position in [0, size()). */
  Id at(std::size_t position) const noexcept {
    assert(position < size_);
    return Id{ids_[position]};
  }

  /** @brief Return the current zero-based position of an assigned ID. */
  std::size_t position_of(Id id) const noexcept {
    assert(id.value < size_);
    if constexpr (SimdSearch) {
      return find_permutation_id_simd(ids_, size_, id.value);
    } else {
      return find_permutation_id_scalar(ids_, size_, id.value);
    }
  }

  /** @brief Return the successor of an assigned, non-last ID. */
  Id successor(Id id) const noexcept { return at(position_of(id) + 1); }

  /** @brief Insert the next ID at position in [0, size()] when size() < 256. */
  Id insert(std::size_t position) noexcept {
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

}  // namespace pixie::tree::detail
