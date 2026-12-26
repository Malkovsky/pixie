#pragma once

/** @file elias_fano.h
 * @brief Duplicate-preserving Elias–Fano monotone integer vectors.
 */

#include <pixie/detail/serialization_frame.h>
#include <pixie/integer_vector.h>
#include <pixie/integer_vector/packed.h>
#include <pixie/memory_usage.h>
#include <pixie/packed_bit_builder.h>
#include <pixie/rank_select/support.h>

#include <algorithm>
#include <bit>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

namespace pixie {

/**
 * @brief Elias–Fano monotone vector with indexed high bits and packed low bits.
 * @details Values are nondecreasing, including duplicates. Access uses one
 * select; bounds select a high-bit bucket then binary-search its low bits. A
 * move-only owner retains no input. A copyable view borrows aligned immutable
 * serialized bytes for its entire lifetime.
 * @tparam Storage AlignedStorage owner or ReadOnlyStorageView.
 * @tparam Value Unsigned integer value type, at most 64 bits.
 */
template <StorageImplementation Storage,
          IntegerVectorValue Value = std::uint64_t>
  requires(std::same_as<Storage, AlignedStorage> ||
           std::same_as<Storage, ReadOnlyStorageView>)
class BasicEliasFanoIntegerVector
    : public MonotoneIntegerVectorBase<
          BasicEliasFanoIntegerVector<Storage, Value>,
          Value>,
      public SerializationBase<BasicEliasFanoIntegerVector<Storage, Value>> {
 public:
  /** @brief Stored integer type. */
  using value_type = Value;
  /** @brief Count and position type. */
  using size_type = std::size_t;

  /** @brief Construct an empty vector. */
  BasicEliasFanoIntegerVector() = default;

  /** @brief Views copy borrowed spans; owners cannot copy borrowed supports. */
  BasicEliasFanoIntegerVector(const BasicEliasFanoIntegerVector&)
    requires std::same_as<Storage, ReadOnlyStorageView>
  = default;
  BasicEliasFanoIntegerVector& operator=(const BasicEliasFanoIntegerVector&)
    requires std::same_as<Storage, ReadOnlyStorageView>
  = default;
  BasicEliasFanoIntegerVector(const BasicEliasFanoIntegerVector&)
    requires std::same_as<Storage, AlignedStorage>
  = delete;
  BasicEliasFanoIntegerVector& operator=(const BasicEliasFanoIntegerVector&)
    requires std::same_as<Storage, AlignedStorage>
  = delete;

  /** @brief Transfer storage and the support that borrows it. */
  BasicEliasFanoIntegerVector(BasicEliasFanoIntegerVector&&) noexcept = default;
  BasicEliasFanoIntegerVector& operator=(
      BasicEliasFanoIntegerVector&&) noexcept = default;

  /**
   * @brief Encode nondecreasing values; the input is not retained.
   * @throws std::invalid_argument for decreasing values.
   * @throws std::length_error for unrepresentable dimensions.
   */
  explicit BasicEliasFanoIntegerVector(std::span<const Value> values)
    requires std::same_as<Storage, AlignedStorage>
  {
    if (!std::is_sorted(values.begin(), values.end())) {
      throw std::invalid_argument("Elias-Fano values must be nondecreasing");
    }
    size_ = values.size();
    maximum_ = values.empty() ? 0 : values.back();
    const std::uint64_t ratio = size_ == 0 ? 0 : maximum_ / size_;
    low_width_ = ratio == 0 ? 0 : std::bit_width(ratio) - 1;
    const size_type high_size = checked_high_size();
    std::vector<Value> low;
    low.reserve(size_);
    PackedBitBuilder high;
    high.reserve_bits(high_size);
    for (size_type i = 0; i < size_; ++i) {
      low.push_back(static_cast<Value>(values[i] & low_mask()));
      const size_type position = (values[i] >> low_width_) + i;
      while (high.size_bits() < position) {
        high.write_bits(0,
                        std::min<size_type>(64, position - high.size_bits()));
      }
      high.write_bit(true);
    }
    while (high.size_bits() < high_size) {
      high.write_bits(0, std::min<size_type>(64, high_size - high.size_bits()));
    }
    low_ = LowVector(low);
    high_bits_ = high.take_storage();
    high_ = Support(high_bits_.as_words64(), high_size,
                    Support::SelectSupport::kBoth, size_);
  }

  /** @brief Return the number of values. */
  size_type size_impl() const { return size_; }

  /** @brief Read a valid zero-based position without bounds checking. */
  Value value_at_impl(size_type position) const {
    const std::uint64_t upper = high_.select(position + 1) - position;
    return static_cast<Value>((upper << low_width_) | low_[position]);
  }

  /** @brief Copy a half-open range checked by the integer-vector facade. */
  void copy_to_impl(size_type begin, std::span<Value> output) const {
    for (size_type i = 0; i < output.size(); ++i) {
      output[i] = value_at_impl(begin + i);
    }
  }

  /** @brief Return the first index with value at least x, or size(). */
  size_type lower_bound_index_impl(Value x) const { return bound(x, false); }
  /** @brief Return the first index with value greater than x, or size(). */
  size_type upper_bound_index_impl(Value x) const { return bound(x, true); }

  /** @brief Return inline bytes plus owned allocations, excluding borrowed
   * data. */
  size_type memory_usage_bytes_impl() const {
    size_type bytes = sizeof(*this) + nested_owned_memory_bytes(low_);
    if constexpr (std::same_as<Storage, AlignedStorage>) {
      bytes += high_bits_.allocated_bytes() + nested_owned_memory_bytes(high_);
    }
    return bytes;
  }

  /**
   * @brief Write an eight-byte-aligned, framed version-1 artifact.
   * @throws std::invalid_argument for an unaligned writer offset.
   */
  void serialize_impl(BinaryWriter& writer) const {
    if (writer.size_bytes() % 8 != 0) {
      throw std::invalid_argument("Elias-Fano requires an aligned writer");
    }
    const auto begin =
        detail::begin_frame(writer, ArtifactKind::kEliasFanoVector);
    writer.write_u64(std::numeric_limits<Value>::digits);
    writer.write_size(size_);
    writer.write_u64(maximum_);
    writer.write_size(low_width_);
    low_.serialize(writer);
    high_bits_.serialize(writer);
    if (size_ == 0) {
      // A default-constructed support has no directories. Serialize the
      // canonical initialized empty directories for owners and views alike.
      const RankSelectSupport<AlignedStorage> empty(
          std::span<const std::uint64_t>{}, 0,
          RankSelectSupport<AlignedStorage>::SelectSupport::kBoth, 0);
      empty.serialize(writer);
    } else {
      high_.serialize(writer);
    }
    detail::end_frame(writer, begin);
  }

  /**
   * @brief Restore an owner or zero-copy view; advance reader only on success.
   * @details Quick validation checks dimensions and safe decoded values. Full
   * validation additionally checks ordering and canonical nested padding.
   * View backing bytes must remain aligned, alive, and immutable.
   * @throws std::invalid_argument for malformed or incompatible input.
   * @throws std::length_error for unrepresentable dimensions.
   */
  static BasicEliasFanoIntegerVector deserialize_impl(
      BinaryReader& reader,
      DeserializationValidation validation =
          DeserializationValidation::kQuick) {
    BinaryReader candidate = reader;
    auto payload =
        detail::read_frame(candidate, ArtifactKind::kEliasFanoVector);
    if (payload.read_u64() != std::numeric_limits<Value>::digits) {
      throw std::invalid_argument("Incompatible Elias-Fano artifact");
    }
    BasicEliasFanoIntegerVector result;
    result.size_ = payload.read_size();
    const auto maximum = payload.read_u64();
    if (maximum > std::numeric_limits<Value>::max()) {
      throw std::invalid_argument("Invalid Elias-Fano maximum");
    }
    result.maximum_ = static_cast<Value>(maximum);
    result.low_width_ = payload.read_size();
    const auto high_size = result.checked_high_size();
    result.low_ = LowVector::deserialize(payload, validation);
    result.high_bits_ = Storage::deserialize(payload);
    result.high_ = Support::deserialize(payload, result.high_bits_.as_words64(),
                                        validation);
    payload.require_zero_padding(0);
    const auto words = high_size / 64 + (high_size % 64 != 0);
    if (result.low_.size() != result.size_ ||
        result.low_.width() > result.low_width_ ||
        result.high_bits_.size_bytes() != words * 8 ||
        result.high_.size() != high_size ||
        (high_size != 0 && (!result.high_.supports_select1() ||
                            !result.high_.supports_select0())) ||
        result.high_.rank(high_size) != result.size_) {
      throw std::invalid_argument("Invalid Elias-Fano dimensions");
    }
    if (validation == DeserializationValidation::kFull && high_size % 64 != 0 &&
        !result.high_bits_.as_words64().empty() &&
        (result.high_bits_.as_words64().back() >> (high_size % 64)) != 0) {
      throw std::invalid_argument("Nonzero Elias-Fano high padding");
    }
    Value previous = 0;
    for (size_type i = 0; i < result.size_; ++i) {
      const auto upper = result.high_.select(i + 1) - i;
      if (upper > (maximum >> result.low_width_)) {
        throw std::invalid_argument("Invalid Elias-Fano high bits");
      }
      const Value value = result.value_at_impl(i);
      if (value > maximum || (validation == DeserializationValidation::kFull &&
                              value < previous)) {
        throw std::invalid_argument("Invalid Elias-Fano value order");
      }
      previous = value;
    }
    if ((result.size_ == 0 && maximum != 0) ||
        (result.size_ != 0 && previous != maximum)) {
      throw std::invalid_argument("Invalid Elias-Fano terminal value");
    }
    reader = candidate;
    return result;
  }

 private:
  using LowVector = BasicPackedIntegerVector<Storage, Value>;
  using Support = RankSelectSupport<Storage>;

  std::uint64_t low_mask() const {
    return low_width_ == 0 ? 0 : (std::uint64_t{1} << low_width_) - 1;
  }

  size_type checked_high_size() const {
    if (low_width_ >= std::numeric_limits<Value>::digits) {
      throw std::invalid_argument("Invalid Elias-Fano low width");
    }
    const auto upper = static_cast<std::uint64_t>(maximum_) >> low_width_;
    if (upper >= std::numeric_limits<size_type>::max() - size_) {
      throw std::length_error("Elias-Fano high bits exceed size_t");
    }
    return size_ == 0 ? 0 : static_cast<size_type>(upper) + size_ + 1;
  }

  size_type bound(Value x, bool inclusive) const {
    if (size_ == 0 || x > maximum_) {
      return size_;
    }
    const size_type bucket = static_cast<std::uint64_t>(x) >> low_width_;
    size_type left = bucket == 0 ? 0 : high_.select0(bucket) - (bucket - 1);
    size_type right = high_.select0(bucket + 1) - bucket;
    const auto key = static_cast<Value>(x & low_mask());
    while (left < right) {
      const auto middle = left + (right - left) / 2;
      const auto value = low_[middle];
      if (value < key || (inclusive && value == key)) {
        left = middle + 1;
      } else {
        right = middle;
      }
    }
    return left;
  }

  size_type size_ = 0;
  Value maximum_ = 0;
  size_type low_width_ = 0;
  LowVector low_;
  Storage high_bits_;
  Support high_;
};

/** @brief Owning Elias–Fano vector. */
template <IntegerVectorValue Value = std::uint64_t>
using EliasFanoIntegerVector =
    BasicEliasFanoIntegerVector<AlignedStorage, Value>;
/** @brief Zero-copy Elias–Fano vector borrowing its immutable artifact. */
template <IntegerVectorValue Value = std::uint64_t>
using EliasFanoIntegerVectorView =
    BasicEliasFanoIntegerVector<ReadOnlyStorageView, Value>;

}  // namespace pixie
