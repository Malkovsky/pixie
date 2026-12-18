#pragma once

#include <pixie/bits.h>
#include <pixie/permutations/experimental/insert_only_permutation.h>

#if defined(__AVX512BW__) || defined(__AVX2__)
#include <immintrin.h>
#endif

#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstdlib>

namespace pixie::experimental {

namespace detail {

// Find either an exact ID or the first inclusive block end >= target.
template <bool AtLeast, std::size_t Capacity>
inline std::size_t find_permutation_directory_byte(
    const std::array<std::uint8_t, Capacity>& data,
    std::size_t count,
    std::uint8_t target) noexcept {
  std::size_t i = 0;
#if defined(__AVX512F__) && defined(__AVX512BW__)
  const auto needle = _mm512_set1_epi8(static_cast<char>(target));
  for (; i < count; i += 64) {
    const auto active = first_bits_mask(count - i);
    const auto values = _mm512_maskz_loadu_epi8(active, data.data() + i);
    const auto matches = _mm512_mask_cmp_epu8_mask(
        active, values, needle, AtLeast ? _MM_CMPINT_GE : _MM_CMPINT_EQ);
    if (matches) {
      return i + std::countr_zero(matches);
    }
  }
#elif defined(__AVX2__)
  if constexpr (Capacity >= 32) {
    const auto needle = _mm256_set1_epi8(static_cast<char>(target));
    for (; i + 32 <= count; i += 32) {
      const auto values =
          _mm256_loadu_si256(reinterpret_cast<const __m256i*>(data.data() + i));
      const auto rhs = AtLeast ? _mm256_max_epu8(values, needle) : needle;
      const auto matches = static_cast<std::uint32_t>(
          _mm256_movemask_epi8(_mm256_cmpeq_epi8(values, rhs)));
      if (matches) {
        return i + std::countr_zero(matches);
      }
    }
  }
  if constexpr (Capacity >= 16) {
    if (i + 16 <= count) {
      const auto values =
          _mm_loadu_si128(reinterpret_cast<const __m128i*>(data.data() + i));
      const auto key = _mm_set1_epi8(static_cast<char>(target));
      const auto rhs = AtLeast ? _mm_max_epu8(values, key) : key;
      const auto matches = static_cast<std::uint32_t>(
          _mm_movemask_epi8(_mm_cmpeq_epi8(values, rhs)));
      if (matches) {
        return i + std::countr_zero(matches);
      }
      i += 16;
    }
  }
#endif
  for (; i < count; ++i) {
    if (AtLeast ? data[i] >= target : data[i] == target) {
      return i;
    }
  }
  return count;
}

// All live inclusive ends are below 255 before a successful insertion.
template <std::size_t Capacity>
inline void increment_permutation_directory(
    std::array<std::uint8_t, Capacity>& data,
    std::size_t first,
    std::size_t count) noexcept {
  std::size_t i = first;
#if defined(__AVX512F__) && defined(__AVX512BW__)
  const auto one = _mm512_set1_epi8(1);
  for (; i < count; i += 64) {
    const auto active = first_bits_mask(count - i);
    const auto values = _mm512_maskz_loadu_epi8(active, data.data() + i);
    _mm512_mask_storeu_epi8(data.data() + i, active,
                            _mm512_add_epi8(values, one));
  }
#elif defined(__AVX2__)
  if constexpr (Capacity >= 32) {
    const auto one = _mm256_set1_epi8(1);
    for (; i + 32 <= count; i += 32) {
      auto* address = reinterpret_cast<__m256i*>(data.data() + i);
      _mm256_storeu_si256(address,
                          _mm256_add_epi8(_mm256_loadu_si256(address), one));
    }
  }
  if constexpr (Capacity >= 16) {
    if (i + 16 <= count) {
      auto* address = reinterpret_cast<__m128i*>(data.data() + i);
      _mm_storeu_si128(
          address, _mm_add_epi8(_mm_loadu_si128(address), _mm_set1_epi8(1)));
      i += 16;
    }
  }
#endif
  for (; i < count; ++i) {
    ++data[i];
  }
}

}  // namespace detail

/**
 * @brief Insert-only successor permutation with a SIMD-searchable directory.
 * @details Blocks store first ID, last ID and inclusive end position in
 * separate byte arrays. A suffix increment maintains the end positions.
 * All storage is inline; links and block splits follow the scalar design.
 * @tparam BlockSize Maximum block length in [2, 254].
 */
template <std::size_t BlockSize = 16>
class SimdSuccessorPermutation256
    : public InsertOnlyPermutationBase<SimdSuccessorPermutation256<BlockSize>,
                                       std::uint8_t> {
  using Base = InsertOnlyPermutationBase<SimdSuccessorPermutation256<BlockSize>,
                                         std::uint8_t>;
  friend Base;

 public:
  using typename Base::Id;

  /** @brief Construct the identity permutation on [0, count), count <= 256. */
  explicit SimdSuccessorPermutation256(std::size_t count = 0) noexcept
      : size_(count) {
    if (count > kCapacity) {
      std::abort();
    }
    const auto blocks = (count + BlockSize - 1) / BlockSize;
    block_count_ = static_cast<std::uint8_t>(blocks);
    for (std::size_t i = 1; i < count; ++i) {
      next_[i - 1] = static_cast<std::uint8_t>(i);
    }
    std::size_t first = 0;
    for (std::size_t i = 0; i < blocks; ++i) {
      const auto end = (i + 1) * count / blocks;
      first_[i] = static_cast<std::uint8_t>(first);
      last_[i] = ends_[i] = static_cast<std::uint8_t>(end - 1);
      block_ends_[last_[i]] = true;
      first = end;
    }
  }

 private:
  std::size_t size_impl() const noexcept { return size_; }

  Id at_impl(std::size_t position) const noexcept {
    assert(position < size_);
    const auto [block, offset] = locate(position);
    return Id{advance(first_[block], offset)};
  }

  std::size_t position_of_impl(Id id) const noexcept {
    assert(id.value < size_);
    auto current = id.value;
    std::size_t distance = 0;
    while (!block_ends_[current]) {
      current = next_[current];
      ++distance;
    }
    const auto block = detail::find_permutation_directory_byte<false>(
        last_, block_count_, current);
    assert(block < block_count_);
    return ends_[block] - distance;
  }

  Id successor_impl(Id id) const noexcept {
    assert(id.value < size_ && id.value != last_[block_count_ - 1]);
    return Id{next_[id.value]};
  }

  template <class Visitor>
  void for_each_impl(std::size_t first,
                     std::size_t last,
                     Visitor&& visitor) const {
    if (first == last) {
      return;
    }
    auto id = at_impl(first);
    visitor(Id{id});
    for (std::size_t position = first + 1; position < last; ++position) {
      id = successor_impl(id);
      visitor(Id{id});
    }
  }

  Id insert_impl(std::size_t position) noexcept {
    assert(position <= size_ && size_ < kCapacity);
    const auto id = static_cast<std::uint8_t>(size_);
    if (size_ == 0) {
      first_[0] = last_[0] = ends_[0] = id;
      block_ends_[id] = true;
      block_count_ = 1;
      ++size_;
      return Id{id};
    }

    const auto [block, offset] =
        position == 0 ? Location{0, 0} : locate(position - 1);
    if (position == 0) {
      next_[id] = first_[block];
      first_[block] = id;
    } else {
      const auto previous = advance(first_[block], offset);
      next_[id] = next_[previous];
      next_[previous] = id;
      if (previous == last_[block]) {
        block_ends_[previous] = false;
        block_ends_[id] = true;
        last_[block] = id;
      }
    }

    detail::increment_permutation_directory(ends_, block, block_count_);
    ++size_;
    if (ends_[block] - block_start(block) + 1 > BlockSize) {
      split(block);
    }
    return Id{id};
  }

 private:
  static constexpr std::size_t kCapacity = 256;
  static_assert(BlockSize >= 2 && BlockSize <= 254);
  static constexpr std::size_t kHalfBlock = BlockSize / 2;
  static constexpr std::size_t kMaxBlocks = (kCapacity - 1) / kHalfBlock;

  struct Location {
    std::size_t block;
    std::size_t offset;
  };

 private:
  std::size_t block_start(std::size_t block) const noexcept {
    return block == 0 ? 0 : static_cast<std::size_t>(ends_[block - 1]) + 1;
  }

  Location locate(std::size_t position) const noexcept {
    const auto block = detail::find_permutation_directory_byte<true>(
        ends_, block_count_, static_cast<std::uint8_t>(position));
    assert(block < block_count_);
    return {block, position - block_start(block)};
  }

  std::uint8_t advance(std::uint8_t id, std::size_t distance) const noexcept {
    for (std::size_t i = 0; i < distance; ++i) {
      id = next_[id];
    }
    return id;
  }

  void split(std::size_t block) noexcept {
    assert(block_count_ < kMaxBlocks);
    const auto middle = advance(first_[block], kHalfBlock - 1);
    const auto right = block + 1;
    const auto shift = [&](auto& field) {
      std::move_backward(field.begin() + right, field.begin() + block_count_,
                         field.begin() + block_count_ + 1);
    };
    shift(first_);
    shift(last_);
    shift(ends_);
    first_[right] = next_[middle];
    last_[right] = last_[block];
    ends_[right] = ends_[block];
    last_[block] = middle;
    ends_[block] =
        static_cast<std::uint8_t>(block_start(block) + kHalfBlock - 1);
    block_ends_[middle] = true;
    ++block_count_;
  }

 private:
  std::array<std::uint8_t, kCapacity> next_{};
  std::bitset<kCapacity> block_ends_;
  std::uint16_t size_;
  std::uint8_t block_count_;
  std::array<std::uint8_t, kMaxBlocks> first_{};
  std::array<std::uint8_t, kMaxBlocks> last_{};
  std::array<std::uint8_t, kMaxBlocks> ends_{};
};

}  // namespace pixie::experimental
