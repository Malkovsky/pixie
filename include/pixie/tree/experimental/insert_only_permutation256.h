#pragma once

#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <cstddef>
#include <cstdint>

namespace pixie::tree::detail {

/**
 * @brief A permutation of [0, size()) supporting insertion of the next ID.
 * @details A position is the current zero-based rank in the permutation.
 * An ID is the stable value at that position. The permutation maps positions
 * to IDs via at(), and its inverse maps IDs to positions via position_of().
 *
 * Successor links encode the order. A directory of consecutive blocks
 * bounds each local walk. All storage is inline, including space for splits.
 *
 * @par Current use
 * MutableLoudsTree256 uses positions as internal BFS indices and IDs as
 * stable node handles exposed to callers.
 *
 * @tparam BlockSize Maximum block length in [2, 254]. The default balances
 * directory scans and local link walks at the 256-ID capacity.
 */
template <std::size_t BlockSize = 16>
class InsertOnlyPermutation256 {
 public:
  /** @brief Stable ID assigned at construction or insertion. */
  struct Id {
    std::uint8_t value;

    bool operator==(const Id&) const = default;
  };

  /**
   * @brief Construct the identity permutation on [0, count).
   * @pre count <= 256.
   */
  explicit InsertOnlyPermutation256(std::size_t count = 0) noexcept
      : size_(count) {
    assert(count <= kCapacity);
    for (std::size_t i = 1; i < count; ++i) {
      next_[i - 1] = Id{static_cast<std::uint8_t>(i)};
    }

    // Distribute the initial IDs evenly so the last block is also half full
    // whenever there is more than one block.
    block_count_ = (count + BlockSize - 1) / BlockSize;
    std::size_t first = 0;
    for (std::size_t i = 0; i < block_count_; ++i) {
      const auto end = (i + 1) * count / block_count_;

      const Id last_id{static_cast<std::uint8_t>(end - 1)};
      const Id first_id{static_cast<std::uint8_t>(first)};

      blocks_[i] = {first_id, last_id, /*size=*/static_cast<std::uint8_t>(end - first)};
      block_ends_[last_id.value] = true;
      first = end;
    }
  }

  /** @brief Return the number of assigned IDs. */
  std::size_t size() const noexcept { return size_; }

  /** @brief Return the ID at zero-based @p position in [0, size()). */
  Id at(std::size_t position) const noexcept {
    assert(position < size_);
    const auto [block, offset] = locate(position);
    return advance(blocks_[block].first, offset);
  }

  /** @brief Return the current zero-based position of an assigned ID. */
  std::size_t position_of(Id id) const noexcept {
    assert(id.value < size_);
    std::size_t distance = 0;
    while (!block_ends_[id.value]) {
      id = next_[id.value];
      ++distance;
    }

    // Each link advances one position. The marked ID gives us an absolute
    // position once we sum the lengths through its block.
    std::size_t index = 0;
    std::size_t end = blocks_[0].size;
    while (blocks_[index].last != id) {
      ++index;
      assert(index < block_count_);
      end += blocks_[index].size;
    }
    return end - 1 - distance;
  }

  /**
   * @brief Follow one link, including across block boundaries.
   * @pre The assigned ID @p id has a successor.
   */
  Id successor(Id id) const noexcept {
    assert(id.value < size_ && id != blocks_[block_count_ - 1].last);
    return next_[id.value];
  }

  /**
   * @brief Insert and return the next ID at zero-based @p position.
   * @pre position <= size() and size() < 256.
   * @details All earlier IDs keep their relative order.
   */
  Id insert(std::size_t position) noexcept {
    assert(position <= size_ && size_ < kCapacity);
    const Id id{static_cast<std::uint8_t>(size_)};
    if (size_ == 0) {
      blocks_[0] = {id, id, 1};
      block_ends_[id.value] = true;
      block_count_ = 1;
      ++size_;
      return id;
    }

    // At a boundary the new ID joins its predecessor's block.
    const auto [index, offset] =
        position == 0 ? Location{0, 0} : locate(position - 1);
    auto& block = blocks_[index];
    if (position == 0) {
      next_[id.value] = block.first;
      block.first = id;
    } else {
      const Id previous = advance(block.first, offset);
      next_[id.value] = next_[previous.value];
      next_[previous.value] = id;
      if (previous == block.last) {
        block_ends_[previous.value] = false;
        block_ends_[id.value] = true;
        block.last = id;
      }
    }

    ++size_;
    ++block.size;
    if (block.size > BlockSize) {
      split(index);
    }
    return id;
  }

 private:
  static constexpr std::size_t kCapacity = 256;

  // The byte-sized length must also hold BlockSize + 1 during a split.
  static_assert(BlockSize >= 2 && BlockSize <= 254);
  static constexpr std::size_t kHalfBlock = BlockSize / 2;

  // Each block has at least kHalfBlock IDs when there are multiple blocks.
  // After a split, at least one block has an extra ID. Reserve room for
  // that ID when bounding the number of blocks.
  static constexpr std::size_t kMaxBlocks = (kCapacity - 1) / kHalfBlock;

  struct Block {
    Id first;
    Id last;
    std::uint8_t size;
  };

  struct Location {
    std::size_t block;
    std::size_t offset;
  };

 private:
  Location locate(std::size_t position) const noexcept {
    std::size_t block = 0;
    while (position >= blocks_[block].size) {
      position -= blocks_[block].size;
      ++block;
    }
    return {block, position};
  }

  Id advance(Id id, std::size_t distance) const noexcept {
    for (std::size_t i = 0; i < distance; ++i) {
      id = next_[id.value];
    }
    return id;
  }

  void split(std::size_t index) noexcept {
    assert(block_count_ < kMaxBlocks);
    // The old end remains marked. Only the new left end needs a mark.
    auto& left = blocks_[index];
    const Id middle = advance(left.first, kHalfBlock - 1);
    auto right = blocks_.begin() + index + 1;
    auto end = blocks_.begin() + block_count_;
    std::move_backward(right, end, end + 1);

    *right = {next_[middle.value], left.last, BlockSize + 1 - kHalfBlock};
    left.last = middle;
    left.size = kHalfBlock;
    block_ends_[middle.value] = true;
    ++block_count_;
  }

 private:
  std::array<Id, kCapacity> next_{};
  std::bitset<kCapacity> block_ends_;
  std::uint16_t size_;
  std::uint8_t block_count_;
  std::array<Block, kMaxBlocks> blocks_{};

  static_assert(sizeof(next_) == kCapacity);
  static_assert(sizeof(blocks_) == 3 * kMaxBlocks);
};

}  // namespace pixie::tree::detail
