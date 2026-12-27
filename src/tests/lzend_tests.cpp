#include <gtest/gtest.h>
#include <pixie/io/file_output_sink.h>
#include <pixie/io/mapped_file.h>
#include <pixie/lzend/index.h>
#include <pixie/lzend/simple.h>
#include <unistd.h>

#include <algorithm>
#include <array>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <optional>
#include <random>
#include <span>
#include <string>
#include <string_view>
#include <system_error>
#include <type_traits>
#include <utility>
#include <vector>

namespace {

using Symbol = std::uint8_t;
using Phrase = pixie::LzEndPhrase<Symbol>;
using Parsing = pixie::SimpleLzEnd<Symbol>;
using Compact = pixie::LzEnd<Symbol>;
using CompactView = pixie::LzEndView<Symbol>;

std::vector<Symbol> Symbols(std::string_view value) {
  return {value.begin(), value.end()};
}

std::string String(std::span<const Symbol> symbols) {
  return {symbols.begin(), symbols.end()};
}

template <class Index>
std::vector<std::byte> Serialize(const Index& index) {
  pixie::VectorOutputSink sink;
  pixie::BinaryWriter writer(sink);
  index.serialize(writer);
  writer.finish();
  return sink.take();
}

void OverwriteU32(std::vector<std::byte>& bytes,
                  std::size_t offset,
                  std::uint32_t value) {
  for (std::size_t byte = 0; byte < sizeof(value); ++byte) {
    bytes[offset + byte] =
        static_cast<std::byte>((value >> (8 * byte)) & 0xffU);
  }
}

void OverwriteU64(std::vector<std::byte>& bytes,
                  std::size_t offset,
                  std::uint64_t value) {
  for (std::size_t byte = 0; byte < sizeof(value); ++byte) {
    bytes[offset + byte] =
        static_cast<std::byte>((value >> (8 * byte)) & 0xffU);
  }
}

static_assert(!std::is_copy_constructible_v<Compact>);
static_assert(!std::is_copy_assignable_v<Compact>);
static_assert(std::is_nothrow_move_constructible_v<Compact>);
static_assert(std::is_nothrow_move_assignable_v<Compact>);
static_assert(std::is_copy_constructible_v<CompactView>);
static_assert(std::is_copy_assignable_v<CompactView>);
static_assert(!std::is_default_constructible_v<CompactView>);
static_assert(pixie::Deserializable<Compact>);
static_assert(pixie::Deserializable<CompactView>);
static_assert(!std::constructible_from<CompactView, std::span<const Symbol>>);

std::vector<Phrase> naive_lzend(
    std::span<const Symbol> input,
    std::size_t max_phrase_length = std::numeric_limits<std::size_t>::max()) {
  std::vector<Phrase> phrases;
  std::vector<std::size_t> phrase_ends;
  std::size_t position = 0;
  while (position < input.size()) {
    const std::size_t remaining_copy = input.size() - position - 1;
    const std::size_t capped_copy =
        max_phrase_length == std::numeric_limits<std::size_t>::max()
            ? remaining_copy
            : std::min(remaining_copy, max_phrase_length - 1);
    std::size_t best_length = 0;
    std::size_t best_source = Phrase::npos;
    for (std::size_t source = 0; source < phrase_ends.size(); ++source) {
      const std::size_t source_end = phrase_ends[source];
      const std::size_t maximum = std::min(capped_copy, source_end);
      for (std::size_t length = best_length + 1; length <= maximum; ++length) {
        const std::size_t source_begin = source_end - length;
        if (std::equal(
                input.begin() + static_cast<std::ptrdiff_t>(position),
                input.begin() + static_cast<std::ptrdiff_t>(position + length),
                input.begin() + static_cast<std::ptrdiff_t>(source_begin))) {
          best_length = length;
          best_source = source;
        }
      }
    }
    phrases.push_back({best_length == 0 ? Phrase::npos : best_source,
                       best_length + 1, input[position + best_length]});
    position += best_length + 1;
    phrase_ends.push_back(position);
  }
  return phrases;
}

void expect_matches_reference(
    std::span<const Symbol> input,
    std::size_t max_phrase_length = std::numeric_limits<std::size_t>::max()) {
  const pixie::LzEndOptions options{max_phrase_length};
  const Parsing parsing(input, options);
  const std::vector<Phrase> reference = naive_lzend(input, max_phrase_length);

  ASSERT_EQ(parsing.original_size(), input.size());
  ASSERT_EQ(parsing.size(), reference.size());
  EXPECT_EQ(parsing.decode(),
            (std::vector<Symbol>(input.begin(), input.end())));
  for (std::size_t phrase = 0; phrase < reference.size(); ++phrase) {
    const Phrase actual = parsing[phrase];
    EXPECT_EQ(actual.length, reference[phrase].length) << "phrase=" << phrase;
    EXPECT_EQ(actual.extension, reference[phrase].extension)
        << "phrase=" << phrase;
    if (actual.length == 1) {
      EXPECT_EQ(actual.source, Phrase::npos) << "phrase=" << phrase;
    } else {
      EXPECT_LT(actual.source, phrase) << "phrase=" << phrase;
    }
  }
}

void expect_all_ranges(std::span<const Symbol> input,
                       pixie::LzEndOptions options = {}) {
  const Parsing parsing(input, options);
  for (std::size_t left = 0; left <= input.size(); ++left) {
    for (std::size_t right = left; right <= input.size(); ++right) {
      const std::vector<Symbol> expected(
          input.begin() + static_cast<std::ptrdiff_t>(left),
          input.begin() + static_cast<std::ptrdiff_t>(right));
      EXPECT_EQ(parsing.extract(left, right), expected)
          << "left=" << left << " right=" << right;
    }
  }
}

TEST(LzEndTest, EmptyInputProducesEmptyParsing) {
  const Parsing parsing{std::span<const Symbol>()};
  EXPECT_TRUE(parsing.empty());
  EXPECT_EQ(parsing.original_size(), 0u);
  EXPECT_TRUE(parsing.decode().empty());
}

TEST(LzEndTest, PaperExample) {
  const std::array<Symbol, 8> input = {'a', 'b', 'a', 'a', 'b', 'a', 'a', '$'};
  const Parsing parsing(input);
  const std::array<Phrase, 4> expected = {Phrase{Phrase::npos, 1, 'a'},
                                          Phrase{Phrase::npos, 1, 'b'},
                                          Phrase{0, 2, 'a'}, Phrase{2, 4, '$'}};

  ASSERT_EQ(parsing.size(), expected.size());
  for (std::size_t phrase = 0; phrase < expected.size(); ++phrase) {
    EXPECT_EQ(parsing[phrase], expected[phrase]);
  }
  EXPECT_EQ(parsing.decode(),
            (std::vector<Symbol>(input.begin(), input.end())));
}

TEST(LzEndTest, ExhaustiveBinaryInputsMatchGreedyReference) {
  for (std::size_t size = 0; size <= 11; ++size) {
    const std::size_t cases = std::size_t{1} << size;
    for (std::size_t bits = 0; bits < cases; ++bits) {
      std::vector<Symbol> input(size);
      for (std::size_t position = 0; position < size; ++position) {
        input[position] = static_cast<Symbol>('a' + ((bits >> position) & 1));
      }
      expect_matches_reference(input);
    }
  }
}

TEST(LzEndTest, RandomInputsMatchGreedyReference) {
  std::mt19937_64 random(42);
  for (std::size_t test = 0; test < 500; ++test) {
    const std::size_t size = random() % 80;
    const std::size_t alphabet_size = test % 5 == 0 ? 256 : 1 + random() % 12;
    std::vector<Symbol> input(size);
    for (Symbol& symbol : input) {
      symbol = static_cast<Symbol>(random() % alphabet_size);
    }
    expect_matches_reference(input);
  }
}

TEST(LzEndTest, LargeFullByteAlphabetMatchesGreedyReference) {
  std::mt19937_64 random(1729);
  std::vector<Symbol> ordinary(512);
  for (Symbol& symbol : ordinary) {
    symbol = static_cast<Symbol>(random());
  }
  expect_matches_reference(ordinary);

  std::vector<Symbol> input(4097);
  for (Symbol& symbol : input) {
    symbol = static_cast<Symbol>(random());
  }
  expect_matches_reference(input, 1);
}

TEST(LzEndTest, ExhaustiveRangeExtractionMatchesInput) {
  for (std::size_t size = 0; size <= 10; ++size) {
    const std::size_t cases = std::size_t{1} << size;
    for (std::size_t bits = 0; bits < cases; ++bits) {
      std::vector<Symbol> input(size);
      for (std::size_t position = 0; position < size; ++position) {
        input[position] = static_cast<Symbol>('a' + ((bits >> position) & 1));
      }
      expect_all_ranges(input);
    }
  }
}

TEST(LzEndTest, RandomAndLongRepetitiveRangesMatchInput) {
  std::mt19937_64 random(239);
  std::vector<Symbol> input(2048);
  for (Symbol& symbol : input) {
    symbol = static_cast<Symbol>(random() % 7);
  }
  const Parsing parsing(input);
  for (std::size_t query = 0; query < 500; ++query) {
    const std::size_t left = random() % (input.size() + 1);
    const std::size_t right = left + random() % (input.size() - left + 1);
    EXPECT_EQ(parsing.extract(left, right),
              (std::vector<Symbol>(
                  input.begin() + static_cast<std::ptrdiff_t>(left),
                  input.begin() + static_cast<std::ptrdiff_t>(right))));
  }

  const std::vector<Symbol> repeated(8192, Symbol{17});
  const Parsing repeated_parsing(repeated);
  EXPECT_EQ(
      repeated_parsing.extract(123, 8000),
      (std::vector<Symbol>(repeated.begin() + 123, repeated.begin() + 8000)));
}

TEST(LzEndTest, MaximumPhraseLengthMatchesGreedyReference) {
  const std::vector<Symbol> input = {'a', 'b', 'a', 'a', 'b', 'a', 'a', 'b',
                                     'a', 'a', 'b', 'a', 'a', 'b', 'a', 'a'};
  for (std::size_t maximum = 1; maximum <= 6; ++maximum) {
    expect_matches_reference(input, maximum);
    expect_all_ranges(input, pixie::LzEndOptions{maximum});
    const Parsing parsing(input, pixie::LzEndOptions{maximum});
    for (std::size_t phrase = 0; phrase < parsing.size(); ++phrase) {
      EXPECT_LE(parsing[phrase].length, maximum);
    }
  }
}

TEST(LzEndTest, SupportsWiderSymbolsAndNarrowIndexes) {
  const std::array<std::uint16_t, 9> input = {1000, 7, 1000, 7, 1000,
                                              7,    3, 1000, 7};
  const pixie::SimpleLzEnd<std::uint16_t, std::uint8_t> parsing(input);
  EXPECT_EQ(parsing.decode(),
            (std::vector<std::uint16_t>(input.begin(), input.end())));
  EXPECT_EQ(parsing.extract(2, 8),
            (std::vector<std::uint16_t>(input.begin() + 2, input.begin() + 8)));
}

TEST(LzEndTest, RejectsUnrepresentableInputAndZeroMaximum) {
  const std::vector<Symbol> too_large(256, 'a');
  EXPECT_THROW((pixie::SimpleLzEnd<Symbol, std::uint8_t>(too_large)),
               std::length_error);

  const std::array<Symbol, 1> one = {'a'};
  EXPECT_THROW((Parsing(one, pixie::LzEndOptions{0})), std::invalid_argument);
  EXPECT_NO_THROW((Parsing(std::span<const Symbol>(), pixie::LzEndOptions{0})));
}

TEST(LzEndTest, CheckedPhraseAccessAndMemoryAccounting) {
  const std::array<Symbol, 4> input = {'a', 'a', 'a', 'a'};
  const Parsing parsing(input);
  EXPECT_THROW((void)parsing[parsing.size()], std::out_of_range);
  EXPECT_GE(parsing.memory_usage_bytes(), sizeof(parsing));
}

TEST(LzEndTest, ExtractionUsesHalfOpenCheckedRanges) {
  const std::array<Symbol, 8> input = {'a', 'b', 'a', 'a', 'b', 'a', 'a', '$'};
  const Parsing parsing(input);

  EXPECT_TRUE(parsing.extract(0, 0).empty());
  EXPECT_TRUE(parsing.extract(input.size(), input.size()).empty());
  EXPECT_EQ(parsing.extract(2, 7),
            (std::vector<Symbol>{'a', 'a', 'b', 'a', 'a'}));
  EXPECT_EQ(parsing.extract(0, input.size()),
            (std::vector<Symbol>(input.begin(), input.end())));
  EXPECT_THROW((void)parsing.extract(5, 4), std::out_of_range);
  EXPECT_THROW((void)parsing.extract(0, input.size() + 1), std::out_of_range);
}

TEST(LzEndTest, ProtectsNewlinesAndExtractsHalfOpenLineRanges) {
  const std::vector<Symbol> input = Symbols("\nalpha\n\nbeta");
  const pixie::LzEndOptions options{.protect_newlines = true};
  const Parsing parsing(input, options);

  EXPECT_TRUE(parsing.protects_newlines());
  EXPECT_EQ(parsing.line_count(), 4u);
  EXPECT_EQ(String(parsing.extract_lines(0, 1)), "\n");
  EXPECT_EQ(String(parsing.extract_lines(1, 3)), "alpha\n\n");
  EXPECT_EQ(String(parsing.extract_lines(3, 4)), "beta");
  EXPECT_TRUE(parsing.extract_lines(4, 4).empty());
  EXPECT_THROW((void)parsing.extract_lines(3, 2), std::out_of_range);
  EXPECT_THROW((void)parsing.extract_lines(0, 5), std::out_of_range);

  std::size_t newline_extensions = 0;
  std::size_t phrase_end = 0;
  for (std::size_t phrase = 0; phrase < parsing.size(); ++phrase) {
    const Phrase record = parsing[phrase];
    phrase_end += record.length;
    if (record.extension == '\n') {
      ++newline_extensions;
      ASSERT_GT(phrase_end, 0u);
      EXPECT_EQ(input[phrase_end - 1], '\n');
    }
  }
  EXPECT_EQ(newline_extensions, static_cast<std::size_t>(std::count(
                                    input.begin(), input.end(), Symbol{'\n'})));

  const Parsing unprotected(input);
  EXPECT_FALSE(unprotected.protects_newlines());
  EXPECT_THROW((void)unprotected.line_count(), std::logic_error);
  EXPECT_THROW((void)unprotected.extract_lines(0, 0), std::logic_error);
}

TEST(LzEndTest, RandomProtectedLineRangesMatchSource) {
  std::mt19937_64 random(9182);
  for (std::size_t test = 0; test < 120; ++test) {
    std::vector<Symbol> input(random() % 90);
    for (Symbol& symbol : input) {
      symbol = random() % 6 == 0 ? Symbol{'\n'}
                                 : static_cast<Symbol>('a' + random() % 5);
    }

    const pixie::LzEndOptions options{.protect_newlines = true};
    const Parsing parsing(input, options);
    const Compact compact(input, options);
    std::vector<std::size_t> boundaries = {0};
    for (std::size_t position = 0; position < input.size(); ++position) {
      if (input[position] == '\n') {
        boundaries.push_back(position + 1);
      }
    }
    if (!input.empty() && input.back() != '\n') {
      boundaries.push_back(input.size());
    }

    const std::size_t lines = boundaries.size() - 1;
    ASSERT_EQ(parsing.line_count(), lines);
    ASSERT_EQ(compact.line_count(), lines);
    for (std::size_t left = 0; left <= lines; ++left) {
      for (std::size_t right = left; right <= lines; ++right) {
        const std::vector<Symbol> expected(
            input.begin() + static_cast<std::ptrdiff_t>(boundaries[left]),
            input.begin() + static_cast<std::ptrdiff_t>(boundaries[right]));
        EXPECT_EQ(parsing.extract_lines(left, right), expected);
        EXPECT_EQ(compact.extract_lines(left, right), expected);
      }
    }
  }
}

TEST(LzEndTest, KeepsAdditionalArchiveBoundaries) {
  const std::vector<Symbol> input = Symbols("abababababab");
  const std::array<std::size_t, 3> boundaries = {2, 5, input.size()};
  const Parsing parsing(
      input, pixie::LzEndOptions{.protected_boundaries = boundaries});

  std::vector<std::size_t> actual;
  std::size_t phrase_end = 0;
  for (std::size_t phrase = 0; phrase < parsing.size(); ++phrase) {
    phrase_end += parsing[phrase].length;
    actual.push_back(phrase_end);
  }
  for (const std::size_t boundary : boundaries) {
    EXPECT_TRUE(std::binary_search(actual.begin(), actual.end(), boundary));
  }
  EXPECT_EQ(parsing.decode(), input);

  const std::array<std::size_t, 2> unsorted = {5, 2};
  EXPECT_THROW(
      (Parsing(input, pixie::LzEndOptions{.protected_boundaries = unsorted})),
      std::invalid_argument);
  const std::array<std::size_t, 1> zero = {0};
  EXPECT_THROW(
      (Parsing(input, pixie::LzEndOptions{.protected_boundaries = zero})),
      std::invalid_argument);
  const std::array<std::size_t, 1> past_end = {input.size() + 1};
  EXPECT_THROW(
      (Parsing(input, pixie::LzEndOptions{.protected_boundaries = past_end})),
      std::invalid_argument);
}

TEST(LzEndTest, CompactHuffmanIndexMatchesParsingAndAllRanges) {
  const std::vector<Symbol> input =
      Symbols("zero\none\n\ntwo\nzero\none\n\ntwo");
  const pixie::LzEndOptions options{.protect_newlines = true};
  const Parsing parsing(input, options);
  const Compact compact(input, options);

  EXPECT_EQ(compact.extension_encoding(),
            pixie::LzEndExtensionEncoding::kHuffmanWaveletTree);
  ASSERT_EQ(compact.size(), parsing.size());
  EXPECT_EQ(compact.original_size(), input.size());
  EXPECT_EQ(compact.decode(), input);
  EXPECT_EQ(compact.line_count(), 8u);
  EXPECT_EQ(String(compact.extract_lines(1, 5)), "one\n\ntwo\nzero\n");
  EXPECT_EQ(compact.rank_extensions('\n', compact.size()), 7u);
  const std::size_t first_newline_phrase = compact.select_extension('\n', 1);
  ASSERT_LT(first_newline_phrase, compact.size());
  EXPECT_EQ(compact.extension(first_newline_phrase), '\n');
  EXPECT_EQ(compact.text_position_after_phrases(first_newline_phrase + 1), 5u);
  EXPECT_EQ(compact.phrase_count_at_text_position(5), first_newline_phrase + 1);
  EXPECT_EQ(String(compact.extract_phrases(0, first_newline_phrase + 1)),
            "zero\n");
  EXPECT_THROW((void)compact.extension(compact.size()), std::out_of_range);
  EXPECT_THROW((void)compact.rank_extensions('\n', compact.size() + 1),
               std::out_of_range);
  EXPECT_THROW((void)compact.text_position_after_phrases(compact.size() + 1),
               std::out_of_range);
  std::vector<bool> is_phrase_boundary(compact.original_size() + 1);
  is_phrase_boundary[0] = true;
  std::size_t accumulated_length = 0;
  for (std::size_t phrase = 0; phrase < compact.size(); ++phrase) {
    accumulated_length += compact[phrase].length;
    is_phrase_boundary[accumulated_length] = true;
  }
  const auto non_boundary =
      std::find(is_phrase_boundary.begin(), is_phrase_boundary.end(), false);
  ASSERT_NE(non_boundary, is_phrase_boundary.end());
  EXPECT_THROW(
      (void)compact.phrase_count_at_text_position(
          static_cast<std::size_t>(non_boundary - is_phrase_boundary.begin())),
      std::invalid_argument);
  EXPECT_THROW(
      (void)compact.phrase_count_at_text_position(compact.original_size() + 1),
      std::out_of_range);
  EXPECT_THROW((void)compact.extract_phrases(2, 1), std::out_of_range);
  for (std::size_t phrase = 0; phrase < compact.size(); ++phrase) {
    EXPECT_EQ(compact[phrase], parsing[phrase]);
  }
  for (std::size_t left = 0; left <= input.size(); ++left) {
    for (std::size_t right = left; right <= input.size(); ++right) {
      EXPECT_EQ(
          compact.extract(left, right),
          (std::vector<Symbol>(input.begin() + left, input.begin() + right)))
          << "left=" << left << " right=" << right;
    }
  }
}

TEST(LzEndTest, CompactIndexSupportsEmptyAndWideSymbolInputs) {
  const Compact empty{std::span<const Symbol>()};
  EXPECT_TRUE(empty.empty());
  EXPECT_TRUE(empty.decode().empty());

  const std::array<std::uint16_t, 9> input = {1000, 7, 1000, 7, 1000,
                                              7,    3, 1000, 7};
  const pixie::LzEnd<std::uint16_t, std::uint8_t> compact(input);
  EXPECT_EQ(compact.decode(),
            (std::vector<std::uint16_t>(input.begin(), input.end())));
  EXPECT_EQ(compact.extract(2, 8),
            (std::vector<std::uint16_t>(input.begin() + 2, input.begin() + 8)));
}

TEST(LzEndTest, SerializesOwningAndZeroCopyCompactIndexes) {
  const std::vector<Symbol> input = Symbols("zero\none\n\ntwo");
  const Compact original(input, pixie::LzEndOptions{.protect_newlines = true});
  std::vector<std::byte> artifact = Serialize(original);
  const std::vector<std::byte> expected_artifact = artifact;

  pixie::BinaryReader view_reader(artifact);
  const CompactView view = CompactView::deserialize(
      view_reader, pixie::DeserializationValidation::kFull);
  EXPECT_TRUE(view_reader.empty());
  EXPECT_EQ(view.decode(), input);
  EXPECT_EQ(String(view.extract_lines(1, 4)), "one\n\ntwo");
  EXPECT_EQ(Serialize(view), expected_artifact);

  pixie::BinaryReader owner_reader(artifact);
  Compact restored = Compact::deserialize(
      owner_reader, pixie::DeserializationValidation::kFull);
  EXPECT_TRUE(owner_reader.empty());
  artifact.clear();
  artifact.shrink_to_fit();
  EXPECT_EQ(restored.decode(), input);
  EXPECT_EQ(Serialize(restored), expected_artifact);

  std::optional<Compact> source(std::in_place, input);
  Compact moved(std::move(*source));
  source.reset();
  EXPECT_EQ(moved.decode(), input);
}

TEST(LzEndTest, SupportsSequentialCompactArtifacts) {
  const Compact first(Symbols("first\n"),
                      pixie::LzEndOptions{.protect_newlines = true});
  const Compact second(Symbols("second"));
  pixie::VectorOutputSink sink;
  pixie::BinaryWriter writer(sink);
  first.serialize(writer);
  second.serialize(writer);
  writer.finish();
  const std::vector<std::byte> artifacts = sink.take();

  pixie::BinaryReader reader(artifacts);
  const CompactView first_view = CompactView::deserialize(reader);
  const CompactView second_view = CompactView::deserialize(reader);
  EXPECT_TRUE(reader.empty());
  EXPECT_EQ(String(first_view.decode()), "first\n");
  EXPECT_EQ(String(second_view.decode()), "second");
}

TEST(LzEndTest, RejectsMalformedCompactArtifactsTransactionally) {
  const Compact compact(Symbols("alpha\nbeta"),
                        pixie::LzEndOptions{.protect_newlines = true});
  const std::vector<std::byte> valid = Serialize(compact);
  const auto expect_rejected = [](std::vector<std::byte> bytes) {
    pixie::BinaryReader reader(bytes);
    EXPECT_THROW(CompactView::deserialize(reader), std::invalid_argument);
    EXPECT_EQ(reader.position(), 0u);
  };

  auto bad_version = valid;
  OverwriteU32(bad_version, 8, Compact::format_version() + 1);
  expect_rejected(std::move(bad_version));

  auto bad_flags = valid;
  bad_flags[27] = std::byte{0x80};
  expect_rejected(std::move(bad_flags));

  auto bad_codec = valid;
  OverwriteU32(bad_codec, 28, 0);
  expect_rejected(std::move(bad_codec));

  auto bad_reserved = valid;
  OverwriteU32(bad_reserved, 36, 1);
  expect_rejected(std::move(bad_reserved));

  auto bad_size = valid;
  OverwriteU64(bad_size, 16, std::numeric_limits<std::uint64_t>::max());
  expect_rejected(std::move(bad_size));

  auto inconsistent_size = valid;
  OverwriteU64(inconsistent_size, 40, 0);
  expect_rejected(std::move(inconsistent_size));

  auto truncated = valid;
  truncated.resize(40);
  expect_rejected(std::move(truncated));

  for (std::size_t size = 0; size < valid.size(); ++size) {
    pixie::BinaryReader reader(std::span<const std::byte>(valid).first(size));
    EXPECT_THROW(CompactView::deserialize(reader), std::invalid_argument)
        << "accepted truncated size=" << size;
    EXPECT_EQ(reader.position(), 0u);
  }

  std::vector<std::byte> unaligned(valid.size() + 1);
  std::ranges::copy(valid, unaligned.begin() + 1);
  pixie::BinaryReader unaligned_reader(
      std::span<const std::byte>(unaligned).subspan(1));
  EXPECT_THROW(CompactView::deserialize(unaligned_reader),
               std::invalid_argument);
  EXPECT_EQ(unaligned_reader.position(), 0u);
}

template <pixie::LzEndExtensionEncoding Extensions,
          pixie::LzEndBoundaryEncoding Boundaries>
struct EncodingCase {
  static constexpr pixie::LzEndEncodingOptions encoding{Extensions, Boundaries};
};
using EncodingCases = ::testing::Types<
    EncodingCase<pixie::LzEndExtensionEncoding::kPlain,
                 pixie::LzEndBoundaryEncoding::kBitVector>,
    EncodingCase<pixie::LzEndExtensionEncoding::kHuffmanWaveletTree,
                 pixie::LzEndBoundaryEncoding::kBitVector>,
    EncodingCase<pixie::LzEndExtensionEncoding::kHuffmanWaveletTree,
                 pixie::LzEndBoundaryEncoding::kEliasFano>,
    EncodingCase<pixie::LzEndExtensionEncoding::kPlain,
                 pixie::LzEndBoundaryEncoding::kEliasFano>>;
template <class Case>
class LzEndEncodingSpecification : public ::testing::Test {};
TYPED_TEST_SUITE(LzEndEncodingSpecification, EncodingCases);

TYPED_TEST(LzEndEncodingSpecification, MatchesParsingAndEveryShortRange) {
  for (std::size_t pattern = 0; pattern < 128; ++pattern) {
    std::vector<Symbol> input;
    for (std::size_t bits = pattern; bits > 1; bits >>= 1) {
      input.push_back(bits & 1);
    }
    const Parsing parsing(input);
    const Compact owner(parsing, TypeParam::encoding);
    const auto bytes = Serialize(owner);
    pixie::BinaryReader reader(bytes);
    const auto view = CompactView::deserialize(
        reader, pixie::DeserializationValidation::kFull);
    EXPECT_TRUE(reader.empty());
    EXPECT_EQ(owner.decode(), input);
    EXPECT_EQ(view.decode(), input);
    EXPECT_EQ(Serialize(view), bytes);
    EXPECT_EQ(view.extension_encoding(), TypeParam::encoding.extensions);
    EXPECT_EQ(view.boundary_encoding(), TypeParam::encoding.boundaries);
    for (std::size_t p = 0; p < parsing.size(); ++p) {
      EXPECT_EQ(owner[p], parsing[p]);
      EXPECT_EQ(view[p], parsing[p]);
      const auto end = owner.text_position_after_phrases(p + 1);
      EXPECT_EQ(view.phrase_count_at_text_position(end), p + 1);
    }
    for (std::size_t left = 0; left <= input.size(); ++left) {
      for (std::size_t right = left; right <= input.size(); ++right) {
        const std::vector<Symbol> expected(input.begin() + left,
                                           input.begin() + right);
        EXPECT_EQ(owner.extract(left, right), expected);
        EXPECT_EQ(view.extract(left, right), expected);
      }
    }
    for (std::size_t i = 0; i < input.size(); ++i) {
      EXPECT_EQ(owner.access(i), input[i]);
      EXPECT_EQ(view.access(i), input[i]);
      EXPECT_EQ(parsing.access(i), input[i]);
    }
    EXPECT_THROW(owner.access(input.size()), std::out_of_range);
    EXPECT_EQ(owner.select_extension(0, 0), owner.size());
    EXPECT_EQ(owner.select_extension(255, 1), owner.size());
    EXPECT_THROW(owner.extract(0, input.size() + 1), std::out_of_range);
  }
}

TYPED_TEST(LzEndEncodingSpecification,
           ProtectedLinesRandomRangesAndMovedOwners) {
  std::mt19937_64 random(42);
  std::vector<Symbol> input(4097);
  for (auto& symbol : input) {
    symbol = random() % 5 == 0 ? '\n' : 'a' + random() % 4;
  }
  const pixie::LzEndOptions options{.max_phrase_length = 31,
                                    .protect_newlines = true};
  const Parsing reference(input, options);
  Compact source(input, options, TypeParam::encoding);
  Compact owner(std::move(source));
  const auto artifact = Serialize(owner);
  pixie::BinaryReader reader(artifact);
  auto view =
      CompactView::deserialize(reader, pixie::DeserializationValidation::kFull);
  auto copy = view;
  EXPECT_EQ(copy.decode(), input);
  EXPECT_EQ(owner.line_count(), reference.line_count());
  EXPECT_EQ(owner.extract_lines(0, owner.line_count()), input);
  for (std::size_t i = 0; i < 256; ++i) {
    const auto left = random() % (input.size() + 1);
    const auto right = left + random() % (input.size() - left + 1);
    EXPECT_EQ(owner.extract(left, right), reference.extract(left, right));
    EXPECT_EQ(view.extract(left, right), reference.extract(left, right));
    if (left < input.size()) {
      EXPECT_EQ(owner.access(left), input[left]);
      EXPECT_EQ(view.access(left), input[left]);
    }
  }
  std::size_t newlines = 0;
  for (std::size_t p = 0; p < owner.size(); ++p) {
    EXPECT_EQ(owner[p], reference[p]);
    if (owner.extension(p) == '\n') {
      EXPECT_EQ(view.select_extension('\n', ++newlines), p);
    }
    EXPECT_EQ(view.rank_extensions('\n', p + 1), newlines);
  }
}

TYPED_TEST(LzEndEncodingSpecification, FileRoundTripRetainsOnlyMappedStorage) {
  const std::vector<Symbol> expected = {'a',  '\r', '\n', '\0', 'b', '\n',
                                        '\n', 't',  'a',  'i',  'l'};
  const pixie::LzEndOptions options{.protect_newlines = true};
  const Parsing reference(expected, options);
  auto pattern =
      (std::filesystem::temp_directory_path() / "pixie-lzend-mvp-XXXXXX")
          .string();
  const int descriptor = ::mkstemp(pattern.data());
  ASSERT_NE(descriptor, -1);
  ::close(descriptor);
  struct RemoveFile {
    std::filesystem::path path;
    ~RemoveFile() {
      std::error_code error;
      std::filesystem::remove(path, error);
    }
  } cleanup{pattern};

  {
    auto input = expected;
    const Compact owner(input, options, TypeParam::encoding);
    input.clear();
    input.shrink_to_fit();
    pixie::io::FileOutputSink sink(pattern);
    std::array<std::byte, 13> staging{};
    pixie::BinaryWriter writer(sink, staging);
    owner.serialize(writer);
    writer.finish();
  }

  std::optional<Compact> independent;
  {
    const pixie::io::MappedFile mapped(pattern);
    pixie::BinaryReader header_reader(mapped.as_bytes());
    const auto header = pixie::inspect_artifact(header_reader);
    EXPECT_EQ(header.kind, pixie::ArtifactKind::kLzEnd);
    EXPECT_EQ(header.version, Compact::format_version());
    EXPECT_EQ(header.size_bytes, mapped.size_bytes());
    EXPECT_EQ(header_reader.position(), 0u);
    const auto view = [&] {
      pixie::BinaryReader reader(mapped.as_bytes());
      auto result = CompactView::deserialize(
          reader, pixie::DeserializationValidation::kFull);
      EXPECT_TRUE(reader.empty());
      return result;
    }();
    const auto copy = view;
    pixie::BinaryReader owner_reader(mapped.as_bytes());
    independent.emplace(Compact::deserialize(owner_reader));
    ASSERT_TRUE(std::filesystem::remove(pattern));
    EXPECT_EQ(copy.decode(), expected);
    for (std::size_t p = 0; p < expected.size(); ++p) {
      EXPECT_EQ(copy.access(p), expected[p]);
    }
    for (std::size_t left = 0; left <= expected.size(); ++left) {
      EXPECT_EQ(copy.extract(left, expected.size()),
                reference.extract(left, expected.size()));
    }
    EXPECT_EQ(copy.line_count(), 4u);
    EXPECT_EQ(copy.extract_lines(1, 4), reference.extract_lines(1, 4));
    EXPECT_EQ(copy.extract_lines(4, 4), std::vector<Symbol>{});
  }
  EXPECT_EQ(independent->decode(), expected);
}

TYPED_TEST(LzEndEncodingSpecification,
           RoundTripsWideSymbolsAndRejectsTruncation) {
  const std::array<std::uint16_t, 9> input = {65535, 7, 65535, 7, 65535,
                                              7,     0, 65535, 7};
  const pixie::LzEnd<std::uint16_t> owner(input, {}, TypeParam::encoding);
  auto artifact = Serialize(owner);
  pixie::BinaryReader reader(artifact);
  auto restored = pixie::LzEnd<std::uint16_t>::deserialize(
      reader, pixie::DeserializationValidation::kFull);
  EXPECT_EQ(restored.decode(),
            (std::vector<std::uint16_t>(input.begin(), input.end())));
  // Wide-symbol wavelet artifacts have large alphabet tables. Exercise every
  // short prefix and tail plus evenly spaced interior truncations; the outer
  // length check is identical for all interior offsets.
  const auto step = std::max<std::size_t>(1, artifact.size() / 256);
  for (std::size_t size = 0; size < artifact.size(); ++size) {
    if (size >= 128 && size + 128 < artifact.size() && size % step != 0) {
      continue;
    }
    pixie::BinaryReader truncated(
        std::span<const std::byte>(artifact).first(size));
    EXPECT_THROW((void)pixie::LzEndView<std::uint16_t>::deserialize(truncated),
                 std::exception);
    EXPECT_EQ(truncated.position(), 0u);
  }
  auto bad_encoding = artifact;
  OverwriteU32(bad_encoding, 32, 99);
  pixie::BinaryReader bad(bad_encoding);
  EXPECT_THROW((void)pixie::LzEndView<std::uint16_t>::deserialize(bad),
               std::invalid_argument);
  EXPECT_EQ(bad.position(), 0u);
}

}  // namespace
