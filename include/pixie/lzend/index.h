#pragma once

/**
 * @file index.h
 * @brief Serializable storage-backed LZ-End representation.
 */

#include <pixie/detail/serialization_frame.h>
#include <pixie/integer_vector/elias_fano.h>
#include <pixie/integer_vector/packed.h>
#include <pixie/lzend.h>
#include <pixie/lzend/simple.h>
#include <pixie/memory_usage.h>
#include <pixie/packed_bit_builder.h>
#include <pixie/rank_select/support.h>
#include <pixie/serialization.h>
#include <pixie/storage/aligned.h>
#include <pixie/storage/read_only_view.h>
#include <pixie/wavelet_tree/index.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace pixie {

/** @brief Encoding used by the extension-symbol section of an LZ-End file. */
enum class LzEndExtensionEncoding : std::uint32_t {
  /** @brief Extensions are stored in a Huffman-shaped wavelet tree. */
  kHuffmanWaveletTree = 1,
  /** @brief Extensions are stored verbatim as fixed-width symbol bytes. */
  kPlain = 2,
};

/** @brief Phrase-end position encoding in an LZ-End artifact. */
enum class LzEndBoundaryEncoding : std::uint32_t {
  /** @brief Text-length bitvector and rank/select metadata. */
  kBitVector = 0,
  /** @brief Elias–Fano monotone zero-based phrase-end positions. */
  kEliasFano = 1,
};

/** @brief Independent storage choices; neither changes the LZ-End parsing. */
struct LzEndEncodingOptions {
  /** @brief Extension-symbol representation. */
  LzEndExtensionEncoding extensions =
      LzEndExtensionEncoding::kHuffmanWaveletTree;
  /** @brief Phrase-end representation. */
  LzEndBoundaryEncoding boundaries = LzEndBoundaryEncoding::kBitVector;
};

/**
 * @brief Compact, serializable LZ-End index over configurable storage.
 *
 * @details By default, phrase ends use an `n`-bit vector with one bit per
 * phrase end. Source phrase identifiers are packed after mapping literals to
 * zero and copied sources to `source + 1`. The one extension symbol per phrase
 * is stored verbatim or in a Huffman-shaped wavelet tree. Phrase ends can
 * alternatively use Elias–Fano, without a text-length bitvector. This makes
 * extension positions identical to phrase identifiers and permits newline
 * selection without a phrase delimiter symbol.
 *
 * `AlignedStorage` produces an owning, move-only index. `ReadOnlyStorageView`
 * produces a copyable zero-copy view whose serialized backing bytes must stay
 * alive and immutable. The original input is not retained by either form.
 *
 * @tparam Symbol Unsigned source and extension symbol type.
 * @tparam Index Unsigned phrase source and length type.
 * @tparam Storage Owning aligned storage or a read-only storage view.
 */
template <LzEndSymbol Symbol,
          LzEndIndex Index = std::size_t,
          StorageImplementation Storage = AlignedStorage>
  requires(std::same_as<Storage, AlignedStorage> ||
           std::same_as<Storage, ReadOnlyStorageView>)
class LzEndStorageIndex
    : public LzEndBase<LzEndStorageIndex<Symbol, Index, Storage>,
                       Symbol,
                       Index>,
      public SerializationBase<LzEndStorageIndex<Symbol, Index, Storage>> {
 public:
  /** @brief LZ-End facade type. */
  using Base =
      LzEndBase<LzEndStorageIndex<Symbol, Index, Storage>, Symbol, Index>;

  /** @brief Public phrase representation. */
  using phrase_type = typename Base::phrase_type;

  /** @brief Packed source-vector implementation for this storage policy. */
  using source_vector_type = BasicPackedIntegerVector<Storage, Index>;

  /** @brief Extension wavelet-tree implementation for this storage policy. */
  using extension_tree_type = WaveletTreeIndex<Symbol, Storage>;

  /** @brief Return the current native artifact format version. */
  static constexpr std::uint32_t format_version() {
    return kSerializationVersion;
  }

  /** @brief Return the extension encoding used by this representation. */
  LzEndExtensionEncoding extension_encoding() const {
    return encoding_.extensions;
  }

  /** @brief Return the selected phrase-end encoding. */
  LzEndBoundaryEncoding boundary_encoding() const {
    return encoding_.boundaries;
  }

  /**
   * @brief Return one extension symbol by zero-based phrase position.
   * @throws std::out_of_range if @p phrase is not in `[0, size())`.
   */
  Symbol extension(std::size_t phrase) const {
    if (phrase >= size_impl()) {
      throw std::out_of_range("LZ-End extension position is out of range");
    }
    return extension_at(phrase);
  }

  /**
   * @brief Count @p symbol in extensions `[0, phrase_end)`.
   * @details Plain extensions scan the prefix; wavelet extensions use tree
   * rank.
   * @param phrase_end Phrase prefix boundary in `[0, size()]`.
   * @throws std::out_of_range if @p phrase_end is outside that range.
   */
  std::size_t rank_extensions(Symbol symbol, std::size_t phrase_end) const {
    if (phrase_end > size_impl()) {
      throw std::out_of_range("LZ-End extension rank is out of range");
    }
    if (encoding_.extensions == LzEndExtensionEncoding::kHuffmanWaveletTree) {
      return extensions().rank(symbol, phrase_end);
    }
    std::size_t count = 0;
    for (std::size_t i = 0; i < phrase_end; ++i) {
      count += extension_at(i) == symbol;
    }
    return count;
  }

  /**
   * @brief Return the phrase containing the rank-th @p symbol extension.
   * @param rank One-based occurrence rank; zero returns size().
   * @details Plain extensions scan the sequence; wavelet extensions use tree
   * select.
   * @return Zero-based phrase index, or `size()` when absent.
   */
  std::size_t select_extension(Symbol symbol, std::size_t rank) const {
    if (encoding_.extensions == LzEndExtensionEncoding::kHuffmanWaveletTree) {
      return extensions().select(symbol, rank);
    }
    if (rank == 0) {
      return size_impl();
    }
    for (std::size_t i = 0; i < size_impl(); ++i) {
      if (extension_at(i) == symbol && --rank == 0) {
        return i;
      }
    }
    return size_impl();
  }

  /**
   * @brief Return the text position after the first @p phrase_count phrases.
   * @param phrase_count Phrase boundary in `[0, size()]`.
   * @throws std::out_of_range if @p phrase_count is outside that range.
   */
  std::size_t text_position_after_phrases(std::size_t phrase_count) const {
    if (phrase_count > size_impl()) {
      throw std::out_of_range("LZ-End phrase boundary is out of range");
    }
    return text_boundary(phrase_count);
  }

  /**
   * @brief Return how many phrases end at or before a text prefix boundary.
   * @param text_position Text prefix boundary in `[0, original_size()]`.
   * @return A phrase prefix boundary in `[0, size()]`.
   * @throws std::out_of_range if @p text_position is outside the text.
   * @throws std::invalid_argument if it is not also a phrase boundary.
   */
  std::size_t phrase_count_at_text_position(std::size_t text_position) const {
    if (text_position > original_size_) {
      throw std::out_of_range("LZ-End text boundary is out of range");
    }
    if (text_position != 0 && !is_phrase_end(text_position - 1)) {
      throw std::invalid_argument(
          "LZ-End text position is not a phrase boundary");
    }
    return boundary_rank(text_position);
  }

  /**
   * @brief Extract complete phrases in `[first_phrase, last_phrase)`.
   * @throws std::out_of_range if the half-open phrase range is invalid.
   */
  std::vector<Symbol> extract_phrases(std::size_t first_phrase,
                                      std::size_t last_phrase) const {
    if (first_phrase > last_phrase || last_phrase > size_impl()) {
      throw std::out_of_range("LZ-End phrase range is out of range");
    }
    return extract_impl(text_boundary(first_phrase),
                        text_boundary(last_phrase));
  }

  /**
   * @brief Owning indexes are move-only; read-only views are copyable.
   * @details The rank/select metadata borrows the phrase-boundary storage.
   */
  LzEndStorageIndex(const LzEndStorageIndex&)
    requires(std::same_as<Storage, ReadOnlyStorageView>)
  = default;
  LzEndStorageIndex& operator=(const LzEndStorageIndex&)
    requires(std::same_as<Storage, ReadOnlyStorageView>)
  = default;
  LzEndStorageIndex(const LzEndStorageIndex&)
    requires(std::same_as<Storage, AlignedStorage>)
  = delete;
  LzEndStorageIndex& operator=(const LzEndStorageIndex&)
    requires(std::same_as<Storage, AlignedStorage>)
  = delete;
  LzEndStorageIndex(LzEndStorageIndex&&) noexcept = default;
  LzEndStorageIndex& operator=(LzEndStorageIndex&&) noexcept = default;

  /**
   * @brief Build an owning compact index from source symbols.
   * @param input Contiguous symbols retained only during construction.
   * @param options Phrase-length, newline, and permanent-boundary options.
   * @param encoding Independent extension and phrase-end storage choices.
   */
  explicit LzEndStorageIndex(std::span<const Symbol> input,
                             LzEndOptions options = {},
                             LzEndEncodingOptions encoding = {})
    requires(std::same_as<Storage, AlignedStorage>)
  {
    encoding_ = encoding;
    validate_encoding();
    SimpleLzEnd<Symbol, Index> parsing(input, options);
    build_from_parsing(parsing);
  }

  /**
   * @brief Build an owning compact index from an existing parsing.
   * @details The parsing is read through the public LZ-End facade and is not
   * retained.
   */
  explicit LzEndStorageIndex(const SimpleLzEnd<Symbol, Index>& parsing,
                             LzEndEncodingOptions encoding = {})
    requires(std::same_as<Storage, AlignedStorage>)
  {
    encoding_ = encoding;
    validate_encoding();
    build_from_parsing(parsing);
  }

  /** @brief Return the number of phrases. */
  std::size_t size_impl() const noexcept { return sources_.size(); }

  /** @brief Return the represented source length. */
  std::size_t original_size_impl() const noexcept { return original_size_; }

  /** @brief Return whether LF boundaries are permanent. */
  bool protects_newlines_impl() const noexcept { return protects_newlines_; }

  /** @brief Return the protected LF-delimited line count. */
  std::size_t line_count_impl() const {
    if (original_size_ == 0) {
      return 0;
    }
    const std::size_t newlines =
        rank_extensions(static_cast<Symbol>('\n'), size_impl());
    return newlines + static_cast<std::size_t>(extension_at(size_impl() - 1) !=
                                               static_cast<Symbol>('\n'));
  }

  /** @brief Reconstruct one phrase record from the succinct columns. */
  phrase_type phrase_impl(std::size_t position) const {
    const std::size_t begin = phrase_begin(position);
    const std::size_t end = phrase_end(position);
    const Index encoded_source = sources_[position];
    return {
        encoded_source == 0
            ? phrase_type::npos
            : static_cast<Index>(static_cast<std::size_t>(encoded_source) - 1),
        static_cast<Index>(end - begin), extension_at(position)};
  }

  /** @brief Read one valid text position by following sources without
   * allocation. */
  Symbol access_impl(std::size_t position) const {
    for (;;) {
      const auto phrase = boundary_rank(position);
      const auto end = phrase_end(phrase);
      if (position == end - 1) {
        return extension_at(phrase);
      }
      const auto begin = phrase_begin(phrase);
      const auto source = static_cast<std::size_t>(sources_[phrase]) - 1;
      position = phrase_end(source) - (end - begin - 1) + position - begin;
    }
  }

  /**
   * @brief Extract symbols in a checked half-open source range.
   * @details Copied segments follow source links through the boundary index;
   * extension symbols are accessed through the selected extension encoding.
   */
  std::vector<Symbol> extract_impl(std::size_t left, std::size_t right) const {
    std::vector<Symbol> output(right - left);
    if (left == right) {
      return output;
    }

    struct WorkItem {
      std::size_t left;
      std::size_t right;
      std::size_t output_offset;
    };
    std::vector<WorkItem> pending;
    pending.push_back({left, right, 0});

    while (!pending.empty()) {
      WorkItem work = pending.back();
      pending.pop_back();

      while (work.left < work.right) {
        const std::size_t phrase_index = boundary_rank(work.right - 1);
        if (phrase_index >= size_impl()) {
          throw std::logic_error("LZ-End phrase boundaries are incomplete");
        }
        const std::size_t current_end = phrase_end(phrase_index);
        const std::size_t current_begin = phrase_begin(phrase_index);

        if (work.right == current_end) {
          output[work.output_offset + work.right - work.left - 1] =
              extension_at(phrase_index);
          --work.right;
          continue;
        }

        if (work.left < current_begin) {
          pending.push_back({work.left, current_begin, work.output_offset});
          work.output_offset += current_begin - work.left;
          work.left = current_begin;
        }

        const std::size_t encoded_source = sources_[phrase_index];
        const std::size_t copied_length = current_end - current_begin - 1;
        if (encoded_source == 0) {
          throw std::logic_error("LZ-End copied phrase has no source");
        }
        const std::size_t source = encoded_source - 1;
        if (source >= phrase_index || phrase_end(source) < copied_length) {
          throw std::logic_error("LZ-End phrase has an invalid copy source");
        }
        const std::size_t source_begin = phrase_end(source) - copied_length;
        work.left = source_begin + work.left - current_begin;
        work.right = source_begin + work.right - current_begin;
      }
    }
    return output;
  }

  /** @brief Extract a checked line range through extension-symbol select. */
  std::vector<Symbol> extract_lines_impl(std::size_t left,
                                         std::size_t right) const {
    const std::size_t first_phrase = phrase_boundary_for_line(left);
    const std::size_t last_phrase = phrase_boundary_for_line(right);
    return extract_impl(text_boundary(first_phrase),
                        text_boundary(last_phrase));
  }

  /** @brief Return inline bytes plus owned buffers; views exclude borrowed
   * bytes. */
  std::size_t memory_usage_bytes_impl() const noexcept {
    std::size_t bytes = sizeof(*this) + nested_owned_memory_bytes(sources_) +
                        optional_nested_owned_memory_bytes(extensions_) +
                        optional_nested_owned_memory_bytes(phrase_ends_);
    if constexpr (std::same_as<Storage, AlignedStorage>) {
      bytes += boundary_bits_.allocated_bytes() +
               plain_extensions_.allocated_bytes() +
               nested_owned_memory_bytes(boundaries_);
    }
    return bytes;
  }

  /**
   * @brief Serialize one framed canonical LZ-End artifact.
   * @details Nested boundary, source, and wavelet artifacts retain their own
   * validation metadata. The outer feature flag records whether newline line
   * queries are valid.
   */
  void serialize_impl(BinaryWriter& writer) const {
    if (writer.size_bytes() % alignof(std::uint64_t) != 0) {
      throw std::invalid_argument(
          "LZ-End serialization requires an aligned writer offset");
    }
    const auto begin = detail::begin_frame(writer, ArtifactKind::kLzEnd,
                                           kSerializationVersion);
    writer.write_u8(detail::kLittleEndianMarker);
    writer.write_u8(
        static_cast<std::uint8_t>(std::numeric_limits<Symbol>::digits));
    writer.write_u8(
        static_cast<std::uint8_t>(std::numeric_limits<Index>::digits));
    writer.write_u8(protects_newlines_ ? kProtectNewlinesFlag : 0);
    writer.write_u32(static_cast<std::uint32_t>(extension_encoding()));
    writer.write_u32(static_cast<std::uint32_t>(boundary_encoding()));
    writer.write_u32(0);
    writer.write_size(original_size_);
    writer.write_size(size_impl());

    if (encoding_.boundaries == LzEndBoundaryEncoding::kBitVector) {
      boundary_bits_.serialize(writer);
      boundaries_.serialize(writer);
    } else {
      phrase_ends_->serialize(writer);
    }
    writer.align_to(alignof(std::uint64_t));
    sources_.serialize(writer);
    writer.align_to(alignof(std::uint64_t));
    if (encoding_.extensions == LzEndExtensionEncoding::kHuffmanWaveletTree) {
      extensions().serialize(writer);
    } else {
      plain_extensions_.serialize(writer);
    }
    detail::end_frame(writer, begin);
  }

  /**
   * @brief Restore one owning or zero-copy LZ-End artifact.
   * @details A read-only specialization borrows all nested payloads from the
   * reader backing, which must remain alive and immutable. Quick validation
   * checks framing and every reference needed by extraction. Full validation
   * also verifies canonical boundary padding and the protected-newline
   * invariant against decoded content. Failure leaves the caller's reader
   * unchanged through `SerializationBase`.
   */
  static LzEndStorageIndex deserialize_impl(
      BinaryReader& reader,
      DeserializationValidation validation = DeserializationValidation::kQuick)
    requires(std::same_as<Storage, AlignedStorage> ||
             std::same_as<Storage, ReadOnlyStorageView>)
  {
    BinaryReader candidate = reader;
    if constexpr (std::same_as<Storage, ReadOnlyStorageView>) {
      if (reinterpret_cast<std::uintptr_t>(candidate.remaining_bytes().data()) %
              alignof(std::uint64_t) !=
          0) {
        throw std::invalid_argument(
            "Serialized LZ-End artifact is not word aligned");
      }
    }

    auto payload = detail::read_frame(candidate, ArtifactKind::kLzEnd);
    if (payload.read_u8() != detail::kLittleEndianMarker ||
        payload.read_u8() != std::numeric_limits<Symbol>::digits ||
        payload.read_u8() != std::numeric_limits<Index>::digits) {
      throw std::invalid_argument("Incompatible serialized LZ-End artifact");
    }
    const std::uint8_t flags = payload.read_u8();
    if ((flags & ~kKnownFlags) != 0) {
      throw std::invalid_argument("Invalid serialized LZ-End feature flags");
    }
    const auto extension_codec =
        static_cast<LzEndExtensionEncoding>(payload.read_u32());
    const auto boundary_codec =
        static_cast<LzEndBoundaryEncoding>(payload.read_u32());
    if (payload.read_u32() != 0) {
      throw std::invalid_argument("Invalid serialized LZ-End reserved field");
    }

    LzEndStorageIndex result(LoadTag{});
    result.encoding_ = {extension_codec, boundary_codec};
    result.validate_encoding();
    result.original_size_ = payload.read_size();
    const std::size_t phrase_count = payload.read_size();
    result.protects_newlines_ = (flags & kProtectNewlinesFlag) != 0;
    if (boundary_codec == LzEndBoundaryEncoding::kBitVector) {
      result.boundary_bits_ = Storage::deserialize(payload);
      result.boundaries_ = RankSelectSupport<Storage>::deserialize(
          payload, result.boundary_bits_.as_words64(), validation);
    } else {
      result.phrase_ends_.emplace(
          BoundaryVector::deserialize(payload, validation));
    }
    consume_alignment(payload);
    result.sources_ = source_vector_type::deserialize(payload, validation);
    consume_alignment(payload);
    if (extension_codec == LzEndExtensionEncoding::kHuffmanWaveletTree) {
      result.extensions_.emplace(
          extension_tree_type::deserialize(payload, validation));
    } else {
      result.plain_extensions_ = Storage::deserialize(payload);
    }
    payload.require_zero_padding(alignof(std::uint64_t) - 1);
    result.validate(phrase_count, validation);
    reader = candidate;
    return result;
  }

 private:
  struct LoadTag {};

  static constexpr std::uint8_t kSerializationVersion = 1;
  static constexpr std::uint8_t kProtectNewlinesFlag = 1U << 0U;
  static constexpr std::uint8_t kKnownFlags = kProtectNewlinesFlag;

  explicit LzEndStorageIndex(LoadTag) {}

  static void consume_alignment(BinaryReader& reader) {
    const std::size_t remainder = reader.byte_offset() % alignof(std::uint64_t);
    const std::size_t padding =
        remainder == 0 ? 0 : alignof(std::uint64_t) - remainder;
    auto alignment = reader.read_subreader(padding);
    alignment.require_zero_padding(padding);
  }

  static std::size_t extension_alphabet_size(
      std::span<const Symbol> extensions) {
    if (extensions.empty()) {
      return 0;
    }
    const Symbol maximum =
        *std::max_element(extensions.begin(), extensions.end());
    if (maximum >= std::numeric_limits<std::size_t>::max()) {
      throw std::length_error(
          "LZ-End extension alphabet does not fit in size_t");
    }
    return static_cast<std::size_t>(maximum) + 1;
  }

  void build_from_parsing(const SimpleLzEnd<Symbol, Index>& parsing)
    requires(std::same_as<Storage, AlignedStorage>)
  {
    original_size_ = parsing.original_size();
    protects_newlines_ = parsing.protects_newlines();

    PackedBitBuilder boundary_builder;
    if (encoding_.boundaries == LzEndBoundaryEncoding::kBitVector) {
      boundary_builder.reserve_bits(original_size_);
    }
    std::vector<std::uint64_t> phrase_ends;
    if (encoding_.boundaries == LzEndBoundaryEncoding::kEliasFano) {
      phrase_ends.reserve(parsing.size());
    }
    std::size_t end = 0;
    std::vector<Index> encoded_sources;
    std::vector<Symbol> extension_symbols;
    encoded_sources.reserve(parsing.size());
    extension_symbols.reserve(parsing.size());

    for (std::size_t position = 0; position < parsing.size(); ++position) {
      const phrase_type phrase = parsing[position];
      end += static_cast<std::size_t>(phrase.length);
      if (encoding_.boundaries == LzEndBoundaryEncoding::kEliasFano) {
        phrase_ends.push_back(end - 1);
      } else {
        std::size_t zeros = static_cast<std::size_t>(phrase.length) - 1;
        while (zeros != 0) {
          const std::size_t chunk = std::min<std::size_t>(zeros, 64);
          boundary_builder.write_bits(0, chunk);
          zeros -= chunk;
        }
        boundary_builder.write_bit(true);
      }
      encoded_sources.push_back(
          phrase.source == phrase_type::npos
              ? Index{0}
              : static_cast<Index>(static_cast<std::size_t>(phrase.source) +
                                   1));
      extension_symbols.push_back(phrase.extension);
    }

    if (encoding_.boundaries == LzEndBoundaryEncoding::kBitVector) {
      boundary_bits_ = boundary_builder.take_storage();
      boundaries_ = RankSelectSupport<Storage>(
          boundary_bits_.as_words64(), original_size_,
          RankSelectSupport<Storage>::SelectSupport::kSelect1, parsing.size());
    } else {
      phrase_ends_.emplace(phrase_ends);
    }
    sources_ = source_vector_type(encoded_sources);
    if (encoding_.extensions == LzEndExtensionEncoding::kHuffmanWaveletTree) {
      extensions_.emplace(extension_alphabet_size(extension_symbols),
                          extension_symbols, WaveletTreeBuildType::Huffman);
    } else {
      std::vector<std::byte> bytes;
      bytes.reserve(extension_symbols.size() * sizeof(Symbol));
      for (const auto symbol : extension_symbols) {
        for (std::size_t byte = 0; byte < sizeof(Symbol); ++byte) {
          bytes.push_back(static_cast<std::byte>((symbol >> (byte * 8)) & 255));
        }
      }
      plain_extensions_ = Storage(bytes);
    }
  }

  const extension_tree_type& extensions() const {
    if (!extensions_.has_value()) {
      throw std::logic_error("LZ-End extension tree is not initialized");
    }
    return *extensions_;
  }

  std::size_t phrase_begin(std::size_t phrase) const {
    return phrase == 0 ? 0 : boundary_select(phrase) + 1;
  }

  std::size_t phrase_end(std::size_t phrase) const {
    return boundary_select(phrase + 1) + 1;
  }

  std::size_t text_boundary(std::size_t phrases) const {
    return phrases == 0 ? 0 : phrase_end(phrases - 1);
  }

  std::size_t phrase_boundary_for_line(std::size_t line) const {
    if (line == 0) {
      return 0;
    }
    const std::size_t newlines =
        rank_extensions(static_cast<Symbol>('\n'), size_impl());
    if (line <= newlines) {
      return select_extension(static_cast<Symbol>('\n'), line) + 1;
    }
    return size_impl();
  }

  void validate(std::size_t phrase_count,
                DeserializationValidation validation) const {
    if (original_size_ > std::numeric_limits<Index>::max()) {
      throw std::length_error(
          "Serialized LZ-End input does not fit its index type");
    }
    bool valid_boundaries = false;
    if (encoding_.boundaries == LzEndBoundaryEncoding::kBitVector) {
      const std::size_t required_words =
          original_size_ / 64 + (original_size_ % 64 != 0);
      valid_boundaries = boundary_bits_.size_bytes() == required_words * 8 &&
                         boundaries_.size() == original_size_ &&
                         boundaries_.supports_select1() &&
                         boundaries_.rank(original_size_) == phrase_count;
    } else {
      valid_boundaries = phrase_ends_->size() == phrase_count;
    }
    const bool valid_extensions =
        encoding_.extensions == LzEndExtensionEncoding::kPlain
            ? (plain_extensions_.size_bytes() / sizeof(Symbol) ==
                   phrase_count &&
               plain_extensions_.size_bytes() % sizeof(Symbol) == 0)
            : extensions().size() == phrase_count;
    if (!valid_boundaries || !valid_extensions ||
        sources_.size() != phrase_count ||
        (original_size_ == 0) != (phrase_count == 0) ||
        (phrase_count != 0 && phrase_end(phrase_count - 1) != original_size_)) {
      throw std::invalid_argument(
          "Serialized LZ-End sections have inconsistent dimensions");
    }

    for (std::size_t phrase = 0; phrase < phrase_count; ++phrase) {
      const std::size_t begin = phrase_begin(phrase);
      const std::size_t end = phrase_end(phrase);
      if (begin >= end || end > original_size_) {
        throw std::invalid_argument(
            "Serialized LZ-End phrase has invalid boundaries");
      }
      const std::size_t encoded_source = sources_[phrase];
      if (end - begin == 1) {
        if (encoded_source != 0) {
          throw std::invalid_argument("Serialized LZ-End literal has a source");
        }
      } else {
        if (encoded_source == 0 || encoded_source - 1 >= phrase ||
            phrase_end(encoded_source - 1) < end - begin - 1) {
          throw std::invalid_argument(
              "Serialized LZ-End phrase has an invalid source");
        }
      }
    }

    if (validation == DeserializationValidation::kFull &&
        encoding_.boundaries == LzEndBoundaryEncoding::kBitVector &&
        original_size_ % 64 != 0 && !boundary_bits_.as_words64().empty()) {
      const std::uint64_t used_mask =
          (std::uint64_t{1} << (original_size_ % 64)) - 1;
      if ((boundary_bits_.as_words64().back() & ~used_mask) != 0) {
        throw std::invalid_argument(
            "Serialized LZ-End boundary padding is non-zero");
      }
    }

    if (validation == DeserializationValidation::kFull && protects_newlines_) {
      const std::vector<Symbol> content = this->decode();
      for (std::size_t position = 0; position < content.size(); ++position) {
        if (content[position] == static_cast<Symbol>('\n') &&
            !is_phrase_end(position)) {
          throw std::invalid_argument(
              "Serialized LZ-End newline is not a phrase extension");
        }
      }
    }
  }

  using BoundaryVector = BasicEliasFanoIntegerVector<Storage>;

  void validate_encoding() const {
    if ((encoding_.extensions != LzEndExtensionEncoding::kPlain &&
         encoding_.extensions != LzEndExtensionEncoding::kHuffmanWaveletTree) ||
        (encoding_.boundaries != LzEndBoundaryEncoding::kBitVector &&
         encoding_.boundaries != LzEndBoundaryEncoding::kEliasFano)) {
      throw std::invalid_argument("Unsupported LZ-End encoding");
    }
  }

  Symbol extension_at(std::size_t phrase) const {
    if (encoding_.extensions == LzEndExtensionEncoding::kHuffmanWaveletTree) {
      return extensions().access(phrase);
    }
    Symbol symbol = 0;
    const auto bytes = plain_extensions_.as_bytes().subspan(
        phrase * sizeof(Symbol), sizeof(Symbol));
    for (std::size_t byte = 0; byte < sizeof(Symbol); ++byte) {
      symbol |= static_cast<Symbol>(std::to_integer<std::uint8_t>(bytes[byte]))
                << (byte * 8);
    }
    return symbol;
  }

  // Count phrase ends strictly before the zero-based position.
  std::size_t boundary_rank(std::size_t position) const {
    return encoding_.boundaries == LzEndBoundaryEncoding::kBitVector
               ? static_cast<std::size_t>(boundaries_.rank(position))
               : phrase_ends_->lower_bound_index(position);
  }

  std::size_t boundary_select(std::size_t rank) const {
    return encoding_.boundaries == LzEndBoundaryEncoding::kBitVector
               ? static_cast<std::size_t>(boundaries_.select(rank))
               : static_cast<std::size_t>((*phrase_ends_)[rank - 1]);
  }

  bool is_phrase_end(std::size_t position) const {
    return encoding_.boundaries == LzEndBoundaryEncoding::kBitVector
               ? boundaries_[position] != 0
               : phrase_ends_->contains(position);
  }

  std::size_t original_size_ = 0;
  bool protects_newlines_ = false;
  LzEndEncodingOptions encoding_;
  std::optional<BoundaryVector> phrase_ends_;
  Storage plain_extensions_;
  Storage boundary_bits_;
  RankSelectSupport<Storage> boundaries_;
  source_vector_type sources_;
  std::optional<extension_tree_type> extensions_;
};

/** @brief Owning compact LZ-End index. */
template <LzEndSymbol Symbol, LzEndIndex Index = std::size_t>
using LzEnd = LzEndStorageIndex<Symbol, Index, AlignedStorage>;

/** @brief Zero-copy compact LZ-End view over serialized backing bytes. */
template <LzEndSymbol Symbol, LzEndIndex Index = std::size_t>
using LzEndView = LzEndStorageIndex<Symbol, Index, ReadOnlyStorageView>;

}  // namespace pixie
