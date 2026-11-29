#include <gtest/gtest.h>
#include <pixie/file_archive.h>
#include <pixie/serialization.h>

#include <algorithm>
#include <array>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace {

std::vector<std::byte> Bytes(std::string_view value) {
  const auto bytes = std::as_bytes(std::span(value.data(), value.size()));
  return {bytes.begin(), bytes.end()};
}

std::string String(std::span<const std::byte> bytes) {
  return {reinterpret_cast<const char*>(bytes.data()), bytes.size()};
}

template <class Archive>
std::vector<std::byte> Serialize(const Archive& archive) {
  pixie::VectorOutputSink sink;
  pixie::BinaryWriter writer(sink);
  archive.serialize(writer);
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

std::vector<pixie::FileArchiveSource> Sources() {
  return {{.path = "src/main.cpp",
           .content = Bytes("zero\none\n\ntwo"),
           .type = pixie::FileArchiveEntryType::kRegular,
           .mode = 0755},
          {.path = "assets/data.bin",
           .content = {std::byte{0xff}, std::byte{0}, std::byte{'\n'}},
           .type = pixie::FileArchiveEntryType::kRegular,
           .mode = 0644},
          {.path = "current",
           .content = Bytes("src/main.cpp"),
           .type = pixie::FileArchiveEntryType::kSymlink,
           .mode = 0777}};
}

}  // namespace

static_assert(!std::is_copy_constructible_v<pixie::FileArchive>);
static_assert(!std::is_copy_assignable_v<pixie::FileArchive>);
static_assert(std::is_nothrow_move_constructible_v<pixie::FileArchive>);
static_assert(std::is_nothrow_move_assignable_v<pixie::FileArchive>);
static_assert(std::is_copy_constructible_v<pixie::FileArchiveView>);
static_assert(std::is_copy_assignable_v<pixie::FileArchiveView>);
static_assert(std::same_as<pixie::FileArchive,
                           pixie::FileArchiveIndex<pixie::AlignedStorage>>);
static_assert(
    std::same_as<pixie::FileArchiveView,
                 pixie::FileArchiveIndex<pixie::ReadOnlyStorageView>>);
static_assert(pixie::Deserializable<pixie::FileArchive>);
static_assert(pixie::Deserializable<pixie::FileArchiveView>);
static_assert(!std::constructible_from<pixie::FileArchiveView,
                                       std::vector<pixie::FileArchiveSource>>);

TEST(FileArchiveTest, FindsAndExtractsSortedEntries) {
  for (const auto build_type : {pixie::WaveletTreeBuildType::Standard,
                                pixie::WaveletTreeBuildType::Huffman}) {
    const pixie::FileArchive archive(Sources(), build_type);
    ASSERT_EQ(archive.size(), 3u);
    ASSERT_TRUE(archive.find("src/main.cpp").has_value());
    EXPECT_FALSE(archive.find("missing").has_value());

    const std::size_t source = *archive.find("src/main.cpp");
    const auto source_metadata = archive.entry(source);
    EXPECT_EQ(source_metadata.line_count, 4u);
    EXPECT_TRUE(source_metadata.is_text);
    EXPECT_EQ(source_metadata.mode, 0755u);
    EXPECT_EQ(String(archive.extract(source)), "zero\none\n\ntwo");
    EXPECT_EQ(String(archive.extract_lines(source, 0, 2)), "zero\none\n");
    EXPECT_EQ(String(archive.extract_lines(source, 1, 1)), "");
    EXPECT_EQ(String(archive.extract_lines(source, 2, 3)), "\n");
    EXPECT_EQ(String(archive.extract_lines(source, 4, 4)), "");

    const std::size_t binary = *archive.find("assets/data.bin");
    EXPECT_FALSE(archive.entry(binary).is_text);
    EXPECT_THROW(archive.extract_lines(binary, 0, 1), std::invalid_argument);
    EXPECT_EQ(archive.extract(binary), Sources()[1].content);

    const std::size_t symlink = *archive.find("current");
    EXPECT_EQ(archive.entry(symlink).type,
              pixie::FileArchiveEntryType::kSymlink);
    EXPECT_EQ(String(archive.extract(symlink)), "src/main.cpp");
    EXPECT_THROW(archive.extract_lines(symlink, 0, 0), std::invalid_argument);
  }
}

TEST(FileArchiveTest, RetainsInternalViewsAcrossMoves) {
  std::optional<pixie::FileArchive> source(std::in_place, Sources());
  pixie::FileArchive moved(std::move(*source));
  source.reset();

  const std::size_t source_index = *moved.find("src/main.cpp");
  EXPECT_EQ(String(moved.extract_lines(source_index, 1, 4)), "one\n\ntwo");

  pixie::FileArchive assigned(
      {{.path = "placeholder", .content = Bytes("unused")}});
  std::optional<pixie::FileArchive> assignment_source(std::in_place, Sources());
  assigned = std::move(*assignment_source);
  assignment_source.reset();

  const std::size_t assigned_index = *assigned.find("src/main.cpp");
  EXPECT_EQ(String(assigned.extract_lines(assigned_index, 0, 2)),
            "zero\none\n");
}

TEST(FileArchiveTest, SerializesOwningAndReadOnlyQueries) {
  for (const auto build_type : {pixie::WaveletTreeBuildType::Standard,
                                pixie::WaveletTreeBuildType::Huffman}) {
    const pixie::FileArchive archive(Sources(), build_type);
    const std::vector<std::byte> bytes = Serialize(archive);
    pixie::BinaryReader reader(bytes);
    const pixie::FileArchiveView quick = pixie::FileArchiveView::deserialize(
        reader, pixie::DeserializationValidation::kQuick);
    EXPECT_TRUE(reader.empty());
    EXPECT_EQ(quick.build_type(), build_type);
    const std::size_t source = *quick.find("src/main.cpp");
    EXPECT_EQ(String(quick.extract_lines(source, 1, 4)), "one\n\ntwo");

    pixie::BinaryReader full_reader(bytes);
    const pixie::FileArchiveView full = pixie::FileArchiveView::deserialize(
        full_reader, pixie::DeserializationValidation::kFull);
    EXPECT_EQ(String(full.extract(*full.find("current"))), "src/main.cpp");
  }
}

TEST(FileArchiveTest, OwningRestorationCopiesAndSerializesIdentically) {
  const pixie::FileArchive original(Sources());
  std::vector<std::byte> artifact = Serialize(original);
  const std::vector<std::byte> expected = artifact;
  pixie::BinaryReader reader(artifact);
  pixie::FileArchive restored = pixie::FileArchive::deserialize(
      reader, pixie::DeserializationValidation::kFull);
  EXPECT_TRUE(reader.empty());

  artifact.clear();
  artifact.shrink_to_fit();
  EXPECT_EQ(String(restored.extract(*restored.find("src/main.cpp"))),
            "zero\none\n\ntwo");
  EXPECT_EQ(Serialize(restored), expected);
}

TEST(FileArchiveTest, OwnerAndViewSerializeIdentically) {
  const pixie::FileArchive original(Sources());
  const std::vector<std::byte> bytes = Serialize(original);
  pixie::BinaryReader owner_reader(bytes);
  pixie::BinaryReader view_reader(bytes);
  const pixie::FileArchive owner =
      pixie::FileArchive::deserialize(owner_reader);
  const pixie::FileArchiveView view =
      pixie::FileArchiveView::deserialize(view_reader);
  EXPECT_EQ(Serialize(owner), Serialize(view));
}

TEST(FileArchiveTest, SupportsEmptyAndAllZeroContents) {
  std::vector<pixie::FileArchiveSource> sources = {
      {.path = "empty", .content = {}},
      {.path = "zero", .content = std::vector<std::byte>(3, std::byte{0})}};
  const pixie::FileArchive archive(std::move(sources));
  EXPECT_TRUE(archive.extract(*archive.find("empty")).empty());
  EXPECT_EQ(archive.extract(*archive.find("zero")),
            std::vector<std::byte>(3, std::byte{0}));
}

TEST(FileArchiveTest, StreamsTypedBytesAcrossTwoBuildPasses) {
  std::vector<pixie::FileArchiveSourceMetadata> sources = {
      {.path = "text", .type = pixie::FileArchiveEntryType::kRegular},
      {.path = "all-bytes", .type = pixie::FileArchiveEntryType::kRegular}};
  std::array<std::size_t, 2> calls{};
  const auto read_source = [&](const auto& source, auto&& consume) {
    if (source.path == "text") {
      ++calls[0];
      const std::vector<std::byte> bytes = Bytes("x\xe2\x82\xac\n");
      consume(std::span(bytes).first(2));
      consume(std::span(bytes).subspan(2));
      return;
    }
    ++calls[1];
    std::vector<std::byte> bytes(256);
    for (std::size_t value = 0; value < bytes.size(); ++value) {
      bytes[value] = static_cast<std::byte>(value);
    }
    consume(std::span<const std::byte>(bytes));
  };
  const pixie::FileArchive archive(std::move(sources), read_source,
                                   pixie::WaveletTreeBuildType::Huffman);

  EXPECT_EQ(calls, (std::array<std::size_t, 2>{2, 2}));
  EXPECT_EQ(String(archive.extract(*archive.find("text"))), "x\xe2\x82\xac\n");
  EXPECT_TRUE(archive.entry(*archive.find("text")).is_text);
  EXPECT_EQ(archive.entry(*archive.find("text")).line_count, 1u);
  EXPECT_EQ(archive.extract(*archive.find("all-bytes")).size(), 256u);

  const std::vector<std::byte> artifact = Serialize(archive);
  pixie::BinaryReader reader(artifact);
  const auto view = pixie::FileArchiveView::deserialize(
      reader, pixie::DeserializationValidation::kFull);
  EXPECT_TRUE(reader.empty());
  EXPECT_EQ(view.logical_size_bytes(), 261u);
}

TEST(FileArchiveTest, RejectsContentChangedBetweenStreamingPasses) {
  for (std::string_view replacement : {"ba", "a", "abc"}) {
    SCOPED_TRACE(replacement);
    std::size_t pass = 0;
    EXPECT_THROW(
        (pixie::FileArchive({{.path = "changed",
                              .type = pixie::FileArchiveEntryType::kRegular}},
                            [&](const auto&, auto&& consume) {
                              const auto bytes =
                                  Bytes(pass++ == 0 ? "ab" : replacement);
                              consume(std::span<const std::byte>(bytes));
                            })),
        std::invalid_argument);
    EXPECT_EQ(pass, 2u);
  }
}

TEST(FileArchiveTest, PreservesChunksAfterInvalidUtf8) {
  const auto first = Bytes("\xff");
  const auto tail = Bytes("later text\n");
  const pixie::FileArchive archive(
      {{.path = "binary", .type = pixie::FileArchiveEntryType::kRegular}},
      [&](const auto&, auto&& consume) {
        consume(std::span(first));
        consume(std::span(tail));
      });
  auto expected = first;
  expected.insert(expected.end(), tail.begin(), tail.end());
  EXPECT_EQ(archive.extract(0), expected);
  EXPECT_FALSE(archive.entry(0).is_text);
}

TEST(FileArchiveTest, RejectsSerializingAnUninitializedView) {
  const pixie::FileArchiveView view;
  EXPECT_THROW(Serialize(view), std::logic_error);
}

TEST(FileArchiveTest, SerializesAnEmptyArchiveWithoutATerminalSymbol) {
  const pixie::FileArchive archive(
      std::vector<pixie::FileArchiveSourceMetadata>{},
      [](const auto&, auto&&) { FAIL() << "empty archive read a source"; });
  EXPECT_EQ(archive.logical_size_bytes(), 0u);
  const std::vector<std::byte> artifact = Serialize(archive);
  pixie::BinaryReader reader(artifact);
  const auto view = pixie::FileArchiveView::deserialize(
      reader, pixie::DeserializationValidation::kFull);
  EXPECT_TRUE(view.empty());
  EXPECT_EQ(view.logical_size_bytes(), 0u);
}

TEST(FileArchiveTest, RejectsInvalidSourcesAndRanges) {
  EXPECT_THROW(pixie::FileArchive({{.path = "", .content = {}}}),
               std::invalid_argument);
  EXPECT_THROW(pixie::FileArchive({{.path = "same", .content = {}},
                                   {.path = "same", .content = {}}}),
               std::invalid_argument);

  const pixie::FileArchive archive(Sources());
  const std::size_t source = *archive.find("src/main.cpp");
  EXPECT_THROW(archive.extract_lines(source, 3, 2), std::out_of_range);
  EXPECT_THROW(archive.extract_lines(source, 0, 5), std::out_of_range);
  EXPECT_THROW(archive.entry(archive.size()), std::out_of_range);
}

TEST(FileArchiveTest, ValidatesUtf8PathsAndEntryTypes) {
  const auto make_archive = [](std::string path) {
    return pixie::FileArchive({{.path = std::move(path), .content = {}}});
  };

  EXPECT_NO_THROW(make_archive("ascii-\xc2\xa2-\xe2\x82\xac-\xf0\x9f\x98\x80"));
  EXPECT_THROW(make_archive(std::string("nul\0path", 8)),
               std::invalid_argument);
  EXPECT_THROW(make_archive("\x80"), std::invalid_argument);
  EXPECT_THROW(make_archive("\xc2x"), std::invalid_argument);
  EXPECT_THROW(make_archive("\xe0\x80\x80"), std::invalid_argument);
  EXPECT_THROW(make_archive("\xed\xa0\x80"), std::invalid_argument);
  EXPECT_THROW(make_archive("\xf4\x90\x80\x80"), std::invalid_argument);
  EXPECT_THROW(make_archive("\xf0"), std::invalid_argument);
  EXPECT_THROW(pixie::FileArchive(
                   {{.path = "invalid-type",
                     .content = {},
                     .type = static_cast<pixie::FileArchiveEntryType>(2)}}),
               std::invalid_argument);
}

TEST(FileArchiveTest, RejectsMalformedMetadataTransactionally) {
  const pixie::FileArchive archive(Sources());
  const std::vector<std::byte> valid = Serialize(archive);
  const auto expect_rejected =
      [](std::vector<std::byte> bytes,
         pixie::DeserializationValidation validation =
             pixie::DeserializationValidation::kQuick) {
        pixie::BinaryReader reader(bytes);
        EXPECT_THROW(pixie::FileArchiveView::deserialize(reader, validation),
                     std::invalid_argument);
        EXPECT_EQ(reader.position(), 0u);
      };

  auto bad_version = valid;
  OverwriteU32(bad_version, 8, pixie::FileArchive::format_version() + 1);
  expect_rejected(std::move(bad_version));

  auto bad_header_reserved = valid;
  OverwriteU32(bad_header_reserved, 12, 1);
  expect_rejected(std::move(bad_header_reserved));

  auto bad_build_type = valid;
  OverwriteU32(bad_build_type, 24, 2);
  expect_rejected(std::move(bad_build_type));

  auto bad_payload_reserved = valid;
  OverwriteU32(bad_payload_reserved, 28, 1);
  expect_rejected(std::move(bad_payload_reserved));

  auto bad_section_size = valid;
  OverwriteU64(bad_section_size, 48, 0);
  expect_rejected(std::move(bad_section_size));

  constexpr std::size_t kFirstRecord = 72;
  auto bad_type = valid;
  bad_type[kFirstRecord + 52] = std::byte{2};
  expect_rejected(std::move(bad_type));

  auto bad_text_flag = valid;
  bad_text_flag[kFirstRecord + 53] = std::byte{2};
  expect_rejected(std::move(bad_text_flag));

  auto bad_record_reserved = valid;
  bad_record_reserved[kFirstRecord + 54] = std::byte{1};
  expect_rejected(std::move(bad_record_reserved));

  const std::size_t padding_begin =
      72 + archive.file_table_bytes() + archive.path_storage_bytes();
  ASSERT_LT(padding_begin, archive.metadata_bytes());
  auto bad_padding = valid;
  bad_padding[padding_begin] = std::byte{1};
  expect_rejected(std::move(bad_padding));

  auto bad_logical_size = valid;
  OverwriteU64(bad_logical_size, 40, std::numeric_limits<std::uint64_t>::max());
  expect_rejected(std::move(bad_logical_size));

  auto bad_path_bounds = valid;
  OverwriteU64(bad_path_bounds, kFirstRecord + 8,
               std::numeric_limits<std::uint64_t>::max());
  expect_rejected(std::move(bad_path_bounds));

  auto empty_path = valid;
  OverwriteU64(empty_path, kFirstRecord + 8, 0);
  expect_rejected(std::move(empty_path),
                  pixie::DeserializationValidation::kFull);

  auto wrong_derived_text = valid;
  wrong_derived_text[kFirstRecord + 53] = std::byte{1};
  expect_rejected(std::move(wrong_derived_text),
                  pixie::DeserializationValidation::kFull);

  auto unclaimed_content = valid;
  const std::size_t last_record = kFirstRecord + archive.file_table_bytes() *
                                                     (archive.size() - 1) /
                                                     archive.size();
  constexpr std::size_t kContentSize = 3 * sizeof(std::uint64_t);
  OverwriteU64(unclaimed_content, last_record + kContentSize,
               archive.extract(archive.size() - 1).size() - 1);
  expect_rejected(std::move(unclaimed_content),
                  pixie::DeserializationValidation::kFull);
}

TEST(FileArchiveTest, RejectsUnalignedSerializationAndDeserialization) {
  const pixie::FileArchive archive(Sources());
  pixie::VectorOutputSink sink;
  pixie::BinaryWriter writer(sink);
  writer.write_u8(0);
  EXPECT_THROW(archive.serialize(writer), std::invalid_argument);

  const std::vector<std::byte> valid = Serialize(archive);
  std::vector<std::byte> unaligned(valid.size() + 1);
  std::ranges::copy(valid, unaligned.begin() + 1);
  pixie::BinaryReader reader(std::span<const std::byte>(unaligned).subspan(1));
  EXPECT_THROW(pixie::FileArchiveView::deserialize(reader),
               std::invalid_argument);
  EXPECT_EQ(reader.position(), 0u);
}

TEST(FileArchiveTest, ChecksRecordBoundsAndFullRecordOrdering) {
  const pixie::FileArchive archive(Sources());
  const auto valid = Serialize(archive);
  constexpr std::size_t kFirst = 72;
  const auto second = kFirst + archive.file_table_bytes() / archive.size();
  constexpr auto kWord = sizeof(std::uint64_t);
  constexpr auto kMax = std::numeric_limits<std::uint64_t>::max();
  const auto expect_rejected = [](const auto& bytes, auto validation) {
    pixie::BinaryReader owner(bytes), view(bytes);
    EXPECT_THROW((void)pixie::FileArchive::deserialize(owner, validation),
                 std::invalid_argument);
    EXPECT_THROW((void)pixie::FileArchiveView::deserialize(view, validation),
                 std::invalid_argument);
    EXPECT_EQ(owner.position(), 0u);
    EXPECT_EQ(view.position(), 0u);
  };

  const std::pair<std::size_t, std::uint64_t> bounds[] = {
      {kFirst, kMax},
      {kFirst + kWord, kMax},
      {kFirst + 2 * kWord, kMax},
      {kFirst + 3 * kWord, kMax},
      {kFirst + 4 * kWord, kMax},
      {kFirst + 5 * kWord, kMax},
      {second + 5 * kWord, 1},  // A symlink has no line index.
  };
  for (const auto& [offset, value] : bounds) {
    SCOPED_TRACE(offset);
    auto bad = valid;
    OverwriteU64(bad, offset, value);
    expect_rejected(bad, pixie::DeserializationValidation::kQuick);
  }

  auto duplicate_path = valid;
  std::ranges::copy(std::span(valid).subspan(kFirst, 2 * kWord),
                    duplicate_path.begin() + second);
  auto invalid_utf8 = valid;
  invalid_utf8[kFirst + archive.file_table_bytes()] = std::byte{0xff};
  auto gap = valid;
  OverwriteU64(gap, kFirst + 2 * kWord, 1);
  auto wrong_newline_base = valid;
  OverwriteU64(wrong_newline_base, kFirst + 4 * kWord, 1);
  for (const auto* bad :
       {&duplicate_path, &invalid_utf8, &gap, &wrong_newline_base}) {
    pixie::BinaryReader quick(*bad);
    ASSERT_NO_THROW((void)pixie::FileArchiveView::deserialize(quick));
    EXPECT_TRUE(quick.empty());
    expect_rejected(*bad, pixie::DeserializationValidation::kFull);
  }
}

TEST(FileArchiveTest, RejectsTrailingAndTruncatedArtifacts) {
  const pixie::FileArchive archive(Sources());
  std::vector<std::byte> bytes = Serialize(archive);
  bytes.push_back(std::byte{0});
  pixie::BinaryReader trailing(bytes);
  const auto view = pixie::FileArchiveView::deserialize(trailing);
  EXPECT_EQ(view.size(), 3u);
  EXPECT_FALSE(trailing.empty());

  bytes.resize(16);
  pixie::BinaryReader truncated(bytes);
  EXPECT_THROW(pixie::FileArchiveView::deserialize(truncated),
               std::invalid_argument);
}
