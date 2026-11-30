#pragma once

#include <pixie/integer_vector/packed.h>
#include <pixie/permutation.h>

#include <bit>
#include <vector>

namespace pixie {
/// Bidirectional immutable permutation. Identity maps store only their size.
class StaticPermutation : public StaticPermutationBase<StaticPermutation>,
                          public SerializationBase<StaticPermutation> {
 public:
  /// Construct the empty permutation.
  StaticPermutation() = default;
  /// Construct the identity on <tt>[0, size)</tt> without allocating map
  /// entries.
  static StaticPermutation identity(size_t size) {
    return StaticPermutation(size);
  }

  /** @brief Build an owning permutation from source ordinals in destination
   * order.
   * @param forward Each value in <tt>[0, forward.size())</tt> occurs once.
   * The caller may release or modify the input after construction.
   * @throws std::invalid_argument if an ordinal is repeated or out of range.
   */
  explicit StaticPermutation(std::span<const uint64_t> forward)
      : size_(forward.size()) {
    for (size_t i = 0; i < size_; ++i) {
      if (forward[i] != i) {
        forward_ = PackedIntegerVector<>(forward);
        build_inverse();
        break;
      }
    }
  }

  void serialize_impl(BinaryWriter& writer) const {
    if (writer.size_bytes() % 8) {
      throw std::invalid_argument("Unaligned permutation");
    }
    const auto begin =
        detail::begin_frame(writer, ArtifactKind::kPermutation, 2);
    writer.write_size(size_);
    if (forward_.size()) {
      forward_.write_packed_words(writer);
    }
    detail::end_frame(writer, begin);
  }
  static StaticPermutation deserialize_impl(
      BinaryReader& reader,
      DeserializationValidation validation =
          DeserializationValidation::kQuick) {
    const auto header = inspect_artifact(reader);
    if (header.kind != ArtifactKind::kPermutation ||
        (header.version != 1 && header.version != 2)) {
      throw std::invalid_argument("Incompatible permutation header");
    }
    reader.read_bytes(24);
    auto body = reader.read_subreader(header.size_bytes - 24);
    StaticPermutation result(body.read_size());
    if (body.remaining()) {
      const size_t width = std::bit_width(result.size_ ? result.size_ - 1 : 0);
      result.forward_ =
          header.version == 1
              ? PackedIntegerVector<>::deserialize(body, validation)
              : PackedIntegerVector<>::read_packed_words(body, result.size_,
                                                         width, validation);
      if (result.forward_.size() != result.size_ ||
          result.forward_.width() != width) {
        throw std::invalid_argument("Invalid packed permutation dimensions");
      }
      body.require_zero_padding(0);
      result.build_inverse();
    }
    return result;
  }

 private:
  friend class StaticPermutationBase<StaticPermutation>;
  explicit StaticPermutation(size_t size) : size_(size) {}
  size_t size_impl() const noexcept { return size_; }
  size_t source_impl(size_t i) const {
    if (i >= size_) {
      throw std::out_of_range("Permutation destination");
    }
    return forward_.size() ? forward_[i] : i;
  }
  size_t destination_impl(size_t i) const {
    if (i >= size_) {
      throw std::out_of_range("Permutation source");
    }
    return inverse_.size() ? inverse_[i] : i;
  }
  void build_inverse() {
    std::vector<uint64_t> inverse(size_, size_);
    for (size_t i = 0; i < size_; ++i) {
      const auto source = forward_[i];
      if (source >= size_ || inverse[source] != size_) {
        throw std::invalid_argument("Invalid permutation entry");
      }
      inverse[source] = i;
    }
    inverse_ = PackedIntegerVector<>(inverse);
  }
  size_t size_ = 0;
  PackedIntegerVector<> forward_, inverse_;
};
}  // namespace pixie
