#include <gtest/gtest.h>
#include <pixie/io/file_output_sink.h>
#include <pixie/io/mapped_file.h>
#include <pixie/rank_select/compressed.h>
#include <pixie/rank_select/detail/compressed/select_metadata_search.h>
#include <pixie/rank_select/experimental/packed_prefix_multishift.h>
#include <pixie/rank_select/support.h>
#include <pixie/storage/aligned_builder.h>
#ifdef PIXIE_PASTA_SUPPORT
#include <pixie/rank_select/pasta.h>
#endif
#ifdef SDSL_SUPPORT
#include <pixie/rank_select/sdsl.h>
#endif
#ifdef PIXIE_SUCCINCT_BITVEC_SUPPORT
#include <pixie/rank_select/succinct_bitvec.h>
#endif
#ifdef PIXIE_ORZO_SUPPORT
#include <pixie/rank_select/orzo.h>
#endif

#include <algorithm>
#include <array>
#include <bit>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <new>
#include <random>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

// Deliberately offset a cache-line-aligned allocation. This backend provides
// only bytes/resize, so tests also reject hidden dependencies on as_lines() or
// writable_words64(). Poison fresh bytes to check index initialization.
enum class MetadataFault {
  kNone,
  kMisaligned,
  kWritableSize,
  kReadonlySize,
  kReadonlyAddress,
  kReportedSize,
};

template <std::size_t Offset>
class TestMetadataStorage
    : public pixie::StorageBase<TestMetadataStorage<Offset>> {
 public:
  inline static std::vector<std::size_t> allocations;
  inline static MetadataFault fault = MetadataFault::kNone;
  inline static std::size_t copies_before_failure =
      std::numeric_limits<std::size_t>::max();

  TestMetadataStorage() = default;
  TestMetadataStorage(const TestMetadataStorage& other)
      : backing_(copy_storage(other.backing_)), size_(other.size_) {}
  TestMetadataStorage& operator=(const TestMetadataStorage&) = default;
  TestMetadataStorage(TestMetadataStorage&&) noexcept = default;
  TestMetadataStorage& operator=(TestMetadataStorage&&) noexcept = default;

  std::size_t size_bytes_impl() const {
    return size_ - (size_ != 0 && fault == MetadataFault::kReportedSize);
  }
  std::uint64_t begin_position_impl() const { return 0; }
  std::uint64_t end_position_impl() const { return size_; }

  void resize_impl(std::size_t bits) {
    size_ = (bits + 7) / 8;
    backing_.resize(bits + Offset * 8);
    std::ranges::fill(writable_bytes_impl(), std::byte{0xa5});
    if (size_ != 0) {
      EXPECT_EQ(
          reinterpret_cast<std::uintptr_t>(writable_bytes_impl().data()) % 64,
          view_offset());
      allocations.push_back(backing_.allocated_bytes());
    }
  }

  std::span<const std::byte> as_bytes_impl() const {
    return size_ == 0
               ? std::span<const std::byte>{}
               : backing_.as_bytes().subspan(
                     fault == MetadataFault::kReadonlyAddress ? 0
                                                              : view_offset(),
                     size_ - (fault == MetadataFault::kReadonlySize));
  }

  std::span<std::byte> writable_bytes_impl() {
    return size_ == 0 ? std::span<std::byte>{}
                      : backing_.writable_bytes().subspan(
                            view_offset(),
                            size_ - (fault == MetadataFault::kWritableSize));
  }

  pixie::SplitSpan<const std::byte> segments_impl(std::uint64_t offset,
                                                  std::size_t count) const {
    return pixie::SplitSpan(as_bytes_impl().subspan(offset, count));
  }

  std::size_t allocated_bytes_impl() const {
    return backing_.allocated_bytes();
  }

 private:
  static pixie::AlignedStorageBuilder copy_storage(
      const pixie::AlignedStorageBuilder& source) {
    if (copies_before_failure == 0) {
      throw std::bad_alloc();
    }
    if (copies_before_failure != std::numeric_limits<std::size_t>::max()) {
      --copies_before_failure;
    }
    return source;
  }

  static std::size_t view_offset() {
    return Offset - (fault == MetadataFault::kMisaligned);
  }

  pixie::AlignedStorageBuilder backing_;
  std::size_t size_ = 0;
};

using WordAlignedMetadataStorage = TestMetadataStorage<8>;
using WordAlignedCompressed =
    pixie::RankSelectSupportCompressed<WordAlignedMetadataStorage>;

template <class Support>
std::uint64_t expected_select(const Support& support,
                              bool zero,
                              std::size_t rank,
                              std::uint64_t position) {
  if (rank == 0) {
    return 0;
  }
  const bool enabled =
      zero ? support.supports_select0() : support.supports_select1();
  return enabled ? position : support.size();
}

template <class Support>
void expect_matches_packed_bits(const Support& support,
                                std::span<const std::uint64_t> words) {
  std::size_t ones = 0;
  std::size_t zeros = 0;
  std::string expected;
  expected.reserve(support.size());
  EXPECT_EQ(support.select(0), 0u);
  EXPECT_EQ(support.select0(0), 0u);
  for (std::size_t position = 0; position < support.size(); ++position) {
    const bool value = ((words[position / 64] >> (position % 64)) & 1u) != 0;
    EXPECT_EQ(support.rank(position), ones) << "position=" << position;
    EXPECT_EQ(support.rank0(position), zeros) << "position=" << position;
    EXPECT_EQ(support[position], value) << "position=" << position;
    expected.push_back(value ? '1' : '0');
    if (value) {
      ++ones;
      EXPECT_EQ(support.select(ones),
                expected_select(support, false, ones, position));
    } else {
      ++zeros;
      EXPECT_EQ(support.select0(zeros),
                expected_select(support, true, zeros, position));
    }
  }
  for (const auto boundary :
       {support.size(), std::numeric_limits<std::size_t>::max()}) {
    EXPECT_EQ(support.rank(boundary), ones);
    EXPECT_EQ(support.rank0(boundary), zeros);
  }
  EXPECT_EQ(support.select(ones + 1), support.size());
  EXPECT_EQ(support.select0(zeros + 1), support.size());
  EXPECT_EQ(support.select(std::numeric_limits<std::size_t>::max()),
            support.size());
  EXPECT_EQ(support.select0(std::numeric_limits<std::size_t>::max()),
            support.size());
  EXPECT_EQ(support.to_string(), expected);
}

template <class Check>
void check_sample_boundaries(std::size_t count,
                             std::size_t frequency,
                             const Check& check) {
  check(0);
  check(count + 1);
  if (count == 0) {
    return;
  }
  check(1);
  check(count);
  for (const std::size_t sample : {1u, 2u, 31u, 32u, 33u, 63u, 64u, 65u}) {
    const auto rank = sample * frequency;
    if (rank <= count) {
      check(rank - 1);
      check(rank);
      check(rank + 1);
    }
  }
}

template <class Support>
void expect_select_boundaries(const Support& support,
                              bool zero,
                              std::span<const std::uint64_t> positions,
                              std::size_t frequency,
                              std::size_t block_bits) {
  const auto check = [&](std::size_t rank) {
    const auto expected = rank == 0                  ? 0
                          : rank <= positions.size() ? positions[rank - 1]
                                                     : support.size();
    EXPECT_EQ(zero ? support.select0(rank) : support.select(rank),
              expected_select(support, zero, rank, expected))
        << "zero=" << zero << " rank=" << rank;
  };
  check_sample_boundaries(positions.size(), frequency, check);
  for (std::size_t start = 0; start < support.size(); start += block_bits) {
    const auto rank_at = [&](std::size_t position) {
      return static_cast<std::size_t>(
          std::lower_bound(positions.begin(), positions.end(), position) -
          positions.begin());
    };
    for (const auto end : {start == 0 ? 0 : start - 1, start, start + 1}) {
      const auto rank = rank_at(end);
      EXPECT_EQ(zero ? support.rank0(end) : support.rank(end), rank)
          << "zero=" << zero << " end=" << end;
      check(rank);
      check(rank + 1);
    }
  }
  EXPECT_EQ(zero ? support.rank0(support.size()) : support.rank(support.size()),
            positions.size());
}

template <class Support, class Reference>
void expect_same_queries(const Support& support,
                         const Reference& reference,
                         std::span<const std::size_t> boundaries,
                         std::span<const std::size_t> ranks) {
  EXPECT_EQ(support.size(), reference.size());
  EXPECT_EQ(support.supports_select1(), reference.supports_select1());
  EXPECT_EQ(support.supports_select0(), reference.supports_select0());
  for (const auto boundary : boundaries) {
    EXPECT_EQ(support.rank(boundary), reference.rank(boundary));
    EXPECT_EQ(support.rank0(boundary), reference.rank0(boundary));
  }
  for (const auto rank : ranks) {
    EXPECT_EQ(support.select(rank), reference.select(rank));
    EXPECT_EQ(support.select0(rank), reference.select0(rank));
  }
}

template <class Support>
void expect_empty_disabled_index(const Support& support) {
  EXPECT_TRUE(support.empty());
  EXPECT_FALSE(support.supports_select1());
  EXPECT_FALSE(support.supports_select0());
  EXPECT_EQ(support.to_string(), "");
  EXPECT_EQ(support.rank(1), 0u);
  EXPECT_EQ(support.rank0(1), 0u);
  EXPECT_EQ(support.select(0), 0u);
  EXPECT_EQ(support.select0(0), 0u);
  EXPECT_EQ(support.select(1), 0u);
  EXPECT_EQ(support.select0(1), 0u);
}

void overwrite_u64(std::vector<std::byte>& bytes,
                   std::size_t offset,
                   std::uint64_t value) {
  for (std::size_t byte = 0; byte < sizeof(value); ++byte) {
    bytes[offset + byte] =
        static_cast<std::byte>((value >> (byte * 8)) & 0xffu);
  }
}

void overwrite_u32(std::vector<std::byte>& bytes,
                   std::size_t offset,
                   std::uint32_t value) {
  for (std::size_t byte = 0; byte < sizeof(value); ++byte) {
    bytes[offset + byte] =
        static_cast<std::byte>((value >> (byte * 8)) & 0xffu);
  }
}

struct RankSelectSampleLayout {
  std::size_t select1_begin;
  std::size_t select1_count;
  std::size_t select0_begin;
  std::size_t select0_count;
  std::size_t super_bytes;
  std::size_t basic_bytes;
  std::size_t sample_bytes;
  std::size_t storage_offset;
};

RankSelectSampleLayout locate_rank_select_samples(
    std::span<const std::byte> artifact) {
  pixie::BinaryReader reader(artifact);
  reader.skip(24 + 3 * sizeof(std::uint64_t));
  RankSelectSampleLayout result;
  result.select1_begin = reader.read_size();
  result.select1_count = reader.read_size();
  result.select0_begin = reader.read_size();
  result.select0_count = reader.read_size();
  reader.skip(2 * sizeof(std::uint32_t));
  result.super_bytes = reader.read_size();
  reader.skip(result.super_bytes);
  result.basic_bytes = reader.read_size();
  reader.skip(result.basic_bytes);
  result.sample_bytes = reader.read_size();
  result.storage_offset = reader.position();
  reader.skip(result.sample_bytes);
  return result;
}

template <class Support>
class RankSelectSpecificationTest : public testing::Test {
  static_assert(std::derived_from<Support, pixie::RankSelectBase<Support>>);
};

using RankSelectImplementations = testing::Types<
    pixie::RankSelectSupport<>,
    pixie::RankSelectSupportCompressed<>,
    pixie::RankSelectSupportCompressed<pixie::AlignedStorage, 2048>,
    WordAlignedCompressed
#ifdef PIXIE_PASTA_SUPPORT
    ,
    pixie::PastaRankSelectSupport
#endif
#ifdef SDSL_SUPPORT
    ,
    pixie::SdslRankSelectSupport
#endif
#ifdef PIXIE_SUCCINCT_BITVEC_SUPPORT
    ,
    pixie::SuccinctFastRankSelectSupport
#endif
#ifdef PIXIE_ORZO_SUPPORT
    ,
    pixie::OrzoRankSelectSupport
#endif
    >;
TYPED_TEST_SUITE(RankSelectSpecificationTest, RankSelectImplementations);

TYPED_TEST(RankSelectSpecificationTest, ExhaustiveShortPatterns) {
  for (std::size_t size = 0; size <= 10; ++size) {
    for (std::uint64_t pattern = 0; pattern < (std::uint64_t{1} << size);
         ++pattern) {
      const std::array words{pattern | ~::first_bits_mask(size)};
      const TypeParam support(words, size);
      expect_matches_packed_bits(support, words);
    }
  }
}

template <class Support, bool Exhaustive>
void check_blocks_samples_and_partial_tails() {
  constexpr std::array sizes{
      1u,    63u,    64u,    65u,    255u,    256u,    257u,   511u,  512u,
      513u,  2047u,  2048u,  2049u,  4095u,   4096u,   4097u,  5631u, 5632u,
      5633u, 11263u, 11264u, 11265u, 259071u, 259072u, 259073u};
  std::mt19937_64 rng(42);
  for (const auto size : sizes) {
    for (unsigned pattern = 0; pattern < 4; ++pattern) {
      SCOPED_TRACE(size);
      SCOPED_TRACE(pattern);
      std::vector<std::uint64_t> words((size + 63) / 64);
      for (std::size_t word = 0; word < words.size(); ++word) {
        words[word] = pattern == 0   ? 0
                      : pattern == 1 ? ~std::uint64_t{0}
                      : pattern == 2 ? rng()
                                     : (word % 97 == 0 ? 1 : 0);
      }
      const Support support(words, size);
      if (Exhaustive || size <= 4097) {
        expect_matches_packed_bits(support, words);
      } else {
        std::array<std::vector<std::uint64_t>, 2> positions;
        for (std::size_t p = 0; p < size; ++p) {
          const bool bit = (words[p / 64] >> (p % 64)) & 1u;
          positions[!bit].push_back(p);
        }
        for (const bool zero : {false, true}) {
          // The baseline interval is a multiple of the compressed interval.
          expect_select_boundaries(support, zero, positions[zero], 4096, 512);
        }
      }
    }
  }
}

TYPED_TEST(RankSelectSpecificationTest, BlocksSamplesAndPartialTails) {
  check_blocks_samples_and_partial_tails<TypeParam, false>();
}

TYPED_TEST(RankSelectSpecificationTest, HeavyBlocksSamplesAndPartialTails) {
  check_blocks_samples_and_partial_tails<TypeParam, true>();
}

TYPED_TEST(RankSelectSpecificationTest, SparseAndClusteredSamples) {
  constexpr std::size_t kSize = (1 << 22) + 17;
  std::vector<std::uint64_t> words((kSize + 63) / 64, 0);
  std::vector<std::size_t> positions;
  for (std::size_t position = 0; position < kSize; ++position) {
    if (position < 10000 || position % 4093 == 0 || position + 1 == kSize) {
      words[position / 64] |= std::uint64_t{1} << (position % 64);
      positions.push_back(position);
    }
  }
  const TypeParam support(words, kSize);
  for (std::size_t occurrence = 0; occurrence < positions.size();
       ++occurrence) {
    const auto position = positions[occurrence];
    ASSERT_EQ(support.select(occurrence + 1), position);
    ASSERT_EQ(support.rank(position), occurrence);
    ASSERT_EQ(support.rank(position + 1), occurrence + 1);
  }
  for (std::size_t end = 0; end <= kSize; end += 512) {
    const auto expected = static_cast<std::size_t>(
        std::lower_bound(positions.begin(), positions.end(), end) -
        positions.begin());
    ASSERT_EQ(support.rank(end), expected);
    ASSERT_EQ(support.rank0(end), end - expected);
  }
}

TYPED_TEST(RankSelectSpecificationTest, OwnsNormalizedSourceAndMemory) {
  if constexpr (requires(const TypeParam& support) {
                  support.source_copy_bytes();
                  support.index_logical_bytes();
                }) {
    std::vector<std::uint64_t> source{0x8000000000000001ull,
                                      0x3333333333333333ull, ~std::uint64_t{0},
                                      ~std::uint64_t{0}};
    const auto original = source;
    const TypeParam support(source, 130);
    std::fill(source.begin(), source.end(), 0);
    expect_matches_packed_bits(support, original);
    EXPECT_GE(support.source_copy_bytes(), 3 * sizeof(std::uint64_t));
    EXPECT_GT(support.index_logical_bytes(), 0u);
    // Wrapper fields may be accounted separately from logical directories.
    EXPECT_GE(support.memory_usage_bytes(),
              support.source_copy_bytes() + support.index_logical_bytes());

    const TypeParam clamped(original, std::numeric_limits<std::size_t>::max());
    EXPECT_EQ(clamped.size(), original.size() * 64);
    expect_matches_packed_bits(clamped, original);
  } else {
    GTEST_SKIP() << "Backend borrows its source";
  }
}

TYPED_TEST(RankSelectSpecificationTest, EmptySequence) {
  const std::vector<std::uint64_t> words;
  const TypeParam bits(words, 0);

  EXPECT_TRUE(bits.empty());
  EXPECT_EQ(bits.size(), 0u);
  EXPECT_EQ(bits.rank(0), 0u);
  EXPECT_EQ(bits.rank0(0), 0u);
  EXPECT_EQ(bits.select(0), 0u);
  EXPECT_EQ(bits.select(1), 0u);
  EXPECT_EQ(bits.select0(0), 0u);
  EXPECT_EQ(bits.select0(1), 0u);
  EXPECT_EQ(bits.rank(std::numeric_limits<std::size_t>::max()), 0u);
  EXPECT_EQ(bits.rank0(std::numeric_limits<std::size_t>::max()), 0u);
  EXPECT_EQ(bits.to_string(), "");
}

TYPED_TEST(RankSelectSpecificationTest, RankSelectAndAccessMatchPackedBits) {
  constexpr std::size_t sizes[] = {
      1,   2,   16,  63,   64,   65,    127,   130,   495,   496,   497,
      511, 512, 513, 1024, 4097, 32768, 65535, 65536, 65537, 131073};
  std::mt19937_64 rng(42);

  for (const std::size_t size : sizes) {
    SCOPED_TRACE(size);
    std::vector<std::uint64_t> words((size + 63) / 64);
    for (auto& word : words) {
      word = rng();
    }
    const TypeParam bits(words, size);
    ASSERT_FALSE(bits.empty());
    ASSERT_EQ(bits.size(), size);

    expect_matches_packed_bits(bits, words);
  }
}

TYPED_TEST(RankSelectSpecificationTest, ShortSpansAndDirtyTrailingWords) {
  const std::array<std::vector<std::uint64_t>, 7> sources = {
      std::vector<std::uint64_t>{0, 1},
      {~std::uint64_t{0}, 0},
      {~std::uint64_t{0}, 0, 0b101},
      {~std::uint64_t{0}, ~std::uint64_t{0}},
      {0, ~std::uint64_t{0}},
      {0b1100010110010110},
      {0xaaaaaaaaaaaaaaaa, 0x5555555555555555}};
  constexpr std::array<std::size_t, 7> sizes = {65, 65, 130, 3, 3, 16, 128};
  for (std::size_t i = 0; i < sources.size(); ++i) {
    SCOPED_TRACE(i);
    const TypeParam support(sources[i], sizes[i]);
    ASSERT_EQ(support.size(), sizes[i]);
    expect_matches_packed_bits(support, sources[i]);
  }
}

TYPED_TEST(RankSelectSpecificationTest,
           HeavyLargeRandomSourceAcrossSuperblocks) {
  // Preserve the old stress input's 2^27-bit extent. Exhaustive bit checks are
  // covered above; here check every word boundary and sampled word selections.
  std::vector<std::uint64_t> words(65536 * 32);
  std::mt19937_64 random(42);
  for (auto& word : words) {
    word = random();
  }
  const TypeParam support(words, words.size() * 64);
  ASSERT_EQ(support.size(), words.size() * 64);
  std::size_t ones = 0;
  std::size_t zeros = 0;
  for (std::size_t i = 0; i < words.size(); ++i) {
    const auto position = i * 64;
    const auto one_count = std::popcount(words[i]);
    const auto zero_count = 64 - one_count;
    ASSERT_EQ(support.rank(position), ones) << "word=" << i;
    ASSERT_EQ(support.rank0(position), zeros) << "word=" << i;
    // An odd stride visits all word lanes rather than only block starts.
    if (i % 257 == 0 || i + 1 == words.size()) {
      if (one_count != 0) {
        EXPECT_EQ(support.select(ones + 1),
                  position + std::countr_zero(words[i]));
        EXPECT_EQ(support.select(ones + one_count),
                  position + 63 - std::countl_zero(words[i]));
      }
      if (zero_count != 0) {
        EXPECT_EQ(support.select0(zeros + 1),
                  expected_select(support, true, zeros + 1,
                                  position + std::countr_zero(~words[i])));
        EXPECT_EQ(support.select0(zeros + zero_count),
                  expected_select(support, true, zeros + zero_count,
                                  position + 63 - std::countl_zero(~words[i])));
      }
    }
    ones += one_count;
    zeros += zero_count;
  }
  EXPECT_EQ(support.rank(support.size()), ones);
  EXPECT_EQ(support.rank0(support.size()), zeros);
  EXPECT_EQ(support.select(ones + 1), support.size());
  EXPECT_EQ(support.select0(zeros + 1), support.size());
}

TYPED_TEST(RankSelectSpecificationTest, OptionalSelectDirections) {
  if constexpr (requires { typename TypeParam::SelectSupport; }) {
    using Mode = typename TypeParam::SelectSupport;
    for (const auto size : {16u, 32768u}) {
      for (const auto value : {std::uint64_t{0}, ~std::uint64_t{0},
                               std::uint64_t{0b1100010110010110}}) {
        const std::vector<std::uint64_t> words((size + 63) / 64, value);
        const TypeParam reference(words, size);
        for (const auto mode :
             {Mode::kNone, Mode::kSelect1, Mode::kSelect0, Mode::kBoth}) {
          SCOPED_TRACE(static_cast<unsigned>(mode));
          const TypeParam support(words, size, mode);
          const bool select1 = mode == Mode::kSelect1 || mode == Mode::kBoth;
          const bool select0 = mode == Mode::kSelect0 || mode == Mode::kBoth;
          EXPECT_EQ(support.supports_select1(), select1);
          EXPECT_EQ(support.supports_select0(), select0);
          EXPECT_EQ(support.rank(size), reference.rank(size));
          EXPECT_EQ(support.rank0(size), reference.rank0(size));
          for (const bool zero : {false, true}) {
            const auto total =
                zero ? reference.rank0(size) : reference.rank(size);
            const bool enabled = zero ? select0 : select1;
            for (const auto rank :
                 {std::size_t{0}, std::size_t{1}, std::size_t{16384},
                  std::size_t{16385}, total, total + 1}) {
              const auto expected = rank == 0  ? 0
                                    : !enabled ? size
                                    : zero     ? reference.select0(rank)
                                               : reference.select(rank);
              EXPECT_EQ(zero ? support.select0(rank) : support.select(rank),
                        expected);
            }
          }
        }
      }
    }
  } else {
    GTEST_SKIP() << "Backend does not expose optional select construction";
  }
}

TEST(CompressedRankSelectTest, ExhaustiveShortPatterns) {
  using Support =
      pixie::RankSelectSupportCompressed<pixie::AlignedStorage, 8, 4>;
  for (std::size_t size = 0; size <= 10; ++size) {
    for (std::uint64_t pattern = 0; pattern < (std::uint64_t{1} << size);
         ++pattern) {
      // Keep dirty padding to exercise the logical final-word mask.
      const std::array words{pattern | ~::first_bits_mask(size)};
      const Support support(words, size);
      std::size_t ones = 0;
      std::size_t zeros = 0;
      EXPECT_EQ(support.select(0), 0u);
      EXPECT_EQ(support.select0(0), 0u);
      for (std::size_t position = 0; position < size; ++position) {
        EXPECT_EQ(support.rank(position), ones);
        EXPECT_EQ(support.rank0(position), zeros);
        if ((pattern >> position) & 1) {
          EXPECT_EQ(support.select(++ones), position);
        } else {
          EXPECT_EQ(support.select0(++zeros), position);
        }
      }
      EXPECT_EQ(support.rank(size + 1), ones);
      EXPECT_EQ(support.select(ones + 1), size);
      EXPECT_EQ(support.select0(zeros + 1), size);
    }
  }
}

TEST(CompressedRankSelectTest, CustomStorageOwnsAllMetadataAndReportsBytes) {
  constexpr std::size_t kSuper = 16384;
  constexpr std::size_t kSize = 128 * kSuper + 17;
  using Support =
      pixie::RankSelectSupportCompressed<WordAlignedMetadataStorage, 4096, 2>;
  std::mt19937_64 random(413);
  for (int shape = 0; shape < 3; ++shape) {
    std::vector<std::uint64_t> words((kSize + 63) / 64);
    for (std::size_t position = 0; position < kSize; ++position) {
      const auto super = position / kSuper;
      const bool bit =
          shape == 0 ? (random() & 1)
          : shape == 1
              ? (position % (3 * kSuper + 1) == 0)
              : (super < 32 ? (random() & 1)
                            : (super % 7 == 0 && position % kSuper == 100));
      words[position / 64] |= std::uint64_t{bit} << (position % 64);
    }
    WordAlignedMetadataStorage::allocations.clear();
    const Support support(words, kSize);
    std::size_t expected_bytes = sizeof(Support);
    for (const auto bytes : WordAlignedMetadataStorage::allocations) {
      expected_bytes += bytes;
    }
    EXPECT_GT(WordAlignedMetadataStorage::allocations.size(), 1u);
    EXPECT_EQ(support.memory_usage_bytes(), expected_bytes)
        << "shape=" << shape;

    const pixie::RankSelectSupport<> reference(words, kSize);
    for (const bool zero : {false, true}) {
      const auto total = zero ? reference.rank0(kSize) : reference.rank(kSize);
      for (std::size_t rank = 1; rank <= total; rank += 127) {
        EXPECT_EQ(zero ? support.select0(rank) : support.select(rank),
                  zero ? reference.select0(rank) : reference.select(rank))
            << "shape=" << shape << " zero=" << zero << " rank=" << rank;
      }
      EXPECT_EQ(zero ? support.select0(total) : support.select(total),
                zero ? reference.select0(total) : reference.select(total));
    }
  }
}

TEST(CompressedRankSelectTest, RejectsMisalignedMetadataStorage) {
  using Support =
      pixie::RankSelectSupportCompressed<WordAlignedMetadataStorage>;
  const std::array<std::uint64_t, 1> words{0x1234};
  WordAlignedMetadataStorage::fault = MetadataFault::kMisaligned;
  EXPECT_THROW((Support(words, 64)), std::invalid_argument);
  WordAlignedMetadataStorage::fault = MetadataFault::kNone;
}

TEST(CompressedRankSelectTest, RejectsInconsistentMetadataStorageViews) {
  const std::array<std::uint64_t, 1> words{0x1234};
  using Support =
      pixie::RankSelectSupportCompressed<WordAlignedMetadataStorage>;
  for (const auto fault :
       {MetadataFault::kWritableSize, MetadataFault::kReadonlySize,
        MetadataFault::kReadonlyAddress, MetadataFault::kReportedSize}) {
    WordAlignedMetadataStorage::fault = fault;
    EXPECT_THROW((Support(words, 64)), std::invalid_argument);
    WordAlignedMetadataStorage::fault = MetadataFault::kNone;
  }
}

TYPED_TEST(RankSelectSpecificationTest,
           ConcentratedZeroPopulationAcrossManyBasicBlocks) {
  constexpr std::size_t kZeroBits = 40 * 512;
  constexpr std::size_t kSize = 65536;
  std::vector<std::uint64_t> words(kSize / 64, ~std::uint64_t{0});
  std::fill_n(words.begin(), kZeroBits / 64, 0);
  const TypeParam support(words, kSize);
  EXPECT_EQ(support.rank0(kSize), kZeroBits);
  EXPECT_EQ(support.select0(1), expected_select(support, true, 1, 0));
  EXPECT_EQ(support.select0(10000),
            expected_select(support, true, 10000, 9999));
  EXPECT_EQ(support.select0(kZeroBits),
            expected_select(support, true, kZeroBits, kZeroBits - 1));
  EXPECT_EQ(support.select0(kZeroBits + 1), kSize);
}

TYPED_TEST(RankSelectSpecificationTest,
           HomogeneousSuperblocksAndTerminalLocalRank) {
  using Support = TypeParam;
  for (const std::size_t size : {65536u, 65553u}) {
    for (const std::uint64_t value : {std::uint64_t{0}, ~std::uint64_t{0}}) {
      const std::vector<std::uint64_t> words((size + 63) / 64, value);
      const Support support(words, size);
      for (std::size_t position = 0; position <= size; ++position) {
        EXPECT_EQ(support.rank(position), value == 0 ? 0 : position);
        EXPECT_EQ(
            value == 0 ? support.select0(position) : support.select(position),
            expected_select(support, value == 0, position,
                            position == 0 ? 0 : position - 1));
      }
      EXPECT_EQ(value == 0 ? support.select(1) : support.select0(1), size);
    }
  }
}

TEST(CompressedRankSelectTest,
     WideIntervalsSkipEmptySuperblocksInBothDirections) {
  using Support =
      pixie::RankSelectSupportCompressed<pixie::AlignedStorage, 8, 4>;
  constexpr std::size_t kSuper = 16384;
  constexpr std::size_t kSize = 45 * kSuper + 13;
  const std::array<std::size_t, 18> positions = {
      5 * kSuper + 1,  5 * kSuper + 2,  5 * kSuper + 3,  5 * kSuper + 4,
      9 * kSuper + 1,  9 * kSuper + 2,  20 * kSuper + 1, 20 * kSuper + 2,
      20 * kSuper + 3, 21 * kSuper + 1, 21 * kSuper + 2, 21 * kSuper + 3,
      30 * kSuper + 1, 30 * kSuper + 2, 30 * kSuper + 3, 40 * kSuper + 1,
      40 * kSuper + 2, 40 * kSuper + 3};
  for (const bool invert : {false, true}) {
    std::vector<std::uint64_t> words((kSize + 63) / 64, 0);
    for (const auto position : positions) {
      words[position / 64] |= std::uint64_t{1} << (position % 64);
    }
    if (invert) {
      for (auto& word : words) {
        word = ~word;
      }
    }
    const Support support(words, kSize);
    const pixie::RankSelectSupport<> reference(words, kSize);
    for (std::size_t i = 0; i < positions.size(); ++i) {
      EXPECT_EQ(invert ? support.select0(i + 1) : support.select(i + 1),
                positions[i]);
    }
    EXPECT_EQ(invert ? support.select0(positions.size() + 1)
                     : support.select(positions.size() + 1),
              kSize);
    std::mt19937_64 rng(42);
    for (std::size_t i = 0; i < 10000; ++i) {
      const auto position = rng() % (kSize + 1);
      EXPECT_EQ(support.rank(position), reference.rank(position));
      const auto rank = 1 + rng() % (kSize - positions.size());
      EXPECT_EQ(invert ? support.select(rank) : support.select0(rank),
                invert ? reference.select(rank) : reference.select0(rank));
    }
  }
}

TEST(CompressedRankSelectTest, ExactThresholdAndSampleGroupBoundaries) {
  using Support =
      pixie::RankSelectSupportCompressed<pixie::AlignedStorage, 8, 4>;
  constexpr std::size_t kSuper = 16384;
  constexpr std::size_t kSize = 150 * kSuper + 37;
  std::vector<std::uint64_t> words((kSize + 63) / 64, 0);
  std::vector<std::size_t> positions;
  // Eight occurrences every four superblocks: every coarse gap meets the
  // threshold exactly, and >32 checkpoints cross the packed-group boundary.
  for (std::size_t group = 0; group < 36; ++group) {
    for (std::size_t i = 0; i < 8; ++i) {
      const auto position = group * 4 * kSuper + i * 67;
      words[position / 64] |= std::uint64_t{1} << (position % 64);
      positions.push_back(position);
    }
  }
  const Support support(words, kSize);
  for (std::size_t i = 0; i < positions.size(); ++i) {
    EXPECT_EQ(support.select(i + 1), positions[i]);
    EXPECT_EQ(support.rank(positions[i]), i);
    EXPECT_EQ(support.rank(positions[i] + 1), i + 1);
  }
  EXPECT_EQ(support.select(positions.size() + 1), kSize);
}

TYPED_TEST(RankSelectSpecificationTest,
           LocalCorrectionHandlesConcentratedPopulations) {
  constexpr std::size_t kSize = 16384;
  for (const bool last : {false, true}) {
    for (const bool invert : {false, true}) {
      std::vector<std::uint64_t> words(kSize / 64, 0);
      const std::size_t first_word = last ? words.size() - 8 : 0;
      std::fill_n(words.begin() + first_word, 8, ~std::uint64_t{0});
      if (invert) {
        for (auto& word : words) {
          word = ~word;
        }
      }
      const TypeParam support(words, kSize);
      std::size_t ones = 0;
      std::size_t zeros = 0;
      for (std::size_t position = 0; position < kSize; ++position) {
        EXPECT_EQ(support.rank(position), ones);
        if ((words[position / 64] >> (position % 64)) & 1) {
          EXPECT_EQ(support.select(++ones), position);
        } else {
          ++zeros;
          EXPECT_EQ(support.select0(zeros),
                    expected_select(support, true, zeros, position));
        }
      }
    }
  }
}

TEST(CompressedRankSelectTest, ModesClampingAndCopyMove) {
  using Support = pixie::RankSelectSupportCompressed<>;
  using Mode = Support::SelectSupport;
  const std::array<std::uint64_t, 1> words{0b101101};
  const Support empty;
  EXPECT_EQ(empty.rank(0), 0u);
  EXPECT_FALSE(empty.supports_select1());
  for (const auto mode :
       {Mode::kNone, Mode::kSelect1, Mode::kSelect0, Mode::kBoth}) {
    const Support support(words, 6, mode);
    EXPECT_EQ(support.rank(100), 4u);
    EXPECT_EQ(support.rank0(100), 2u);
    EXPECT_EQ(support.select(0), 0u);
    EXPECT_EQ(support.select0(0), 0u);
    EXPECT_EQ(support.select(4), support.supports_select1() ? 5u : 6u);
    EXPECT_EQ(support.select0(2), support.supports_select0() ? 4u : 6u);
    Support copy = support;
    const Support moved = std::move(copy);
    constexpr std::array<std::size_t, 3> boundaries{0, 6, 100};
    constexpr std::array<std::size_t, 5> ranks{0, 1, 2, 4, 5};
    expect_same_queries(moved, support, boundaries, ranks);
    expect_empty_disabled_index(copy);
  }
  const Support clamped(words, 65);
  EXPECT_EQ(clamped.size(), 64u);
  EXPECT_THROW((Support(words, 6, static_cast<Mode>(4))),
               std::invalid_argument);
}

TEST(CompressedRankSelectTest,
     ModesClampingAndCopyMovePreservePositionSamples) {
  const auto check = []<class Support>() {
    using Mode = typename Support::SelectSupport;
    constexpr std::size_t kSize = 65536 + 19;
    std::vector<std::uint64_t> words((kSize + 63) / 64);
    std::mt19937_64 random(42);
    for (auto& word : words) {
      word = random();
    }
    using Reference = pixie::RankSelectSupport<>;
    for (const auto mode :
         {Mode::kNone, Mode::kSelect1, Mode::kSelect0, Mode::kBoth}) {
      const Reference reference(words, kSize,
                                static_cast<Reference::SelectSupport>(mode));
      constexpr std::array<std::size_t, 4> boundaries{0, 16384, kSize,
                                                      kSize + 100};
      std::vector<std::size_t> ranks{0};
      for (const auto total : {reference.rank(kSize), reference.rank0(kSize)}) {
        for (std::size_t rank = 1; rank <= total; rank += 137) {
          ranks.push_back(rank);
        }
        ranks.push_back(total);
        ranks.push_back(total + 1);
      }
      const Support original(words, kSize, mode);
      Support copy(original);
      Support assigned;
      assigned = copy;
      Support moved(std::move(copy));
      Support move_assigned;
      move_assigned = std::move(assigned);
      for (const Support* support :
           std::array<const Support*, 3>{&original, &moved, &move_assigned}) {
        expect_same_queries(*support, reference, boundaries, ranks);
      }
      for (const Support* empty : {&copy, &assigned}) {
        expect_empty_disabled_index(*empty);
      }
    }
    const Support clamped(words, words.size() * 64 + 1);
    EXPECT_EQ(clamped.size(), words.size() * 64);
    EXPECT_THROW((Support(words, kSize, static_cast<Mode>(4))),
                 std::invalid_argument);
  };
  check.template operator()<pixie::RankSelectSupportCompressed<>>();
  check.template operator()<WordAlignedCompressed>();
}

template <bool Exhaustive>
void check_samples_group_edges_gaps_and_partial_terminal() {
  constexpr std::size_t kSuper = 16384;
  constexpr std::size_t kSize = 100 * kSuper + 37;
  std::mt19937_64 random(731);
  for (int shape = 0; shape < 3; ++shape) {
    std::vector<std::uint64_t> words((kSize + 63) / 64);
    std::array<std::vector<std::uint64_t>, 2> positions;
    for (std::size_t p = 0; p < kSize; ++p) {
      const auto super = p / kSuper;
      const bool bit = shape == 0 ? (random() & 1)
                       : shape == 1
                           ? ((super < 32 || super % 32 == 0) && (random() & 1))
                           : (super % 7 < 3);
      words[p / 64] |= std::uint64_t{bit} << (p % 64);
      positions[!bit].push_back(p);
    }
    // Ignore dirty source padding, including during final-sample construction.
    words.back() |= ~::first_bits_mask(kSize % 64);
    const auto check = [&]<std::size_t Frequency>() {
      const pixie::RankSelectSupportCompressed<pixie::AlignedStorage, Frequency>
          index(words, kSize);
      for (bool zero : {false, true}) {
        if constexpr (!Exhaustive) {
          expect_select_boundaries(index, zero, positions[zero], Frequency,
                                   kSuper);
          continue;
        }
        for (std::size_t k = 1; k <= positions[zero].size(); ++k) {
          const auto result = zero ? index.select0(k) : index.select(k);
          ASSERT_EQ(result, positions[zero][k - 1])
              << "shape=" << shape << " frequency=" << Frequency
              << " zero=" << zero << " rank=" << k;
        }
        EXPECT_EQ(zero ? index.select0(positions[zero].size() + 1)
                       : index.select(positions[zero].size() + 1),
                  kSize);
      }
    };
    check.template operator()<8>();
    check.template operator()<4096>();
    check.template operator()<65536>();
  }
}

TEST(CompressedRankSelectTest, ExactSamplesGroupEdgesGapsAndPartialTerminal) {
  check_samples_group_edges_gaps_and_partial_terminal<false>();
}

TEST(CompressedRankSelectTest,
     HeavyExactSamplesGroupEdgesGapsAndPartialTerminal) {
  check_samples_group_edges_gaps_and_partial_terminal<true>();
}

TEST(CompressedRankSelectTest, CopyMoveAssignmentPreservesMixedDirectories) {
  using Support = pixie::RankSelectSupportCompressed<>;
  constexpr std::size_t kSuper = 16384;
  constexpr std::size_t kSize = 257 * kSuper + 17;
  std::vector<std::uint64_t> words((kSize + 63) / 64, 0);
  for (std::size_t super = 0; super < 257; ++super) {
    if (super % 65 == 0) {
      std::fill_n(words.begin() + super * kSuper / 64, 128, ~std::uint64_t{0});
    } else {
      words[super * kSuper / 64] = 0xffff;
    }
  }
  words.back() =
      ~std::uint64_t{0};  // Ignore dirty padding after 17 valid bits.
  const Support reference(words, kSize);
  Support copy;
  {
    const Support original(words, kSize);
    copy = original;
  }
  const auto check = [&](const Support& support) {
    constexpr std::array<std::size_t, 5> boundaries{
        0, kSuper, 65 * kSuper, kSize, std::numeric_limits<std::size_t>::max()};
    std::vector<std::size_t> ranks{0, 1, 4096, 4097};
    for (const bool zero : {false, true}) {
      const auto total = zero ? reference.rank0(kSize) : reference.rank(kSize);
      ranks.push_back(total);
      ranks.push_back(total + 1);
    }
    expect_same_queries(support, reference, boundaries, ranks);
  };
  check(copy);
  auto& self = copy;
  copy = self;
  check(copy);
  copy = std::move(self);
  check(copy);
  Support moved(words, 1024, Support::SelectSupport::kNone);
  moved = std::move(copy);
  check(moved);
  expect_empty_disabled_index(copy);
  copy = moved;
  check(copy);
}

TEST(CompressedRankSelectTest, FailedCopyAssignmentPreservesBothIndexes) {
  constexpr std::size_t kSuper = 16384;
  constexpr std::size_t kSourceSize = 80 * kSuper + 37;
  constexpr std::size_t kDestinationSize = 4096 + 73;
  std::vector<std::uint64_t> source_words((kSourceSize + 63) / 64);
  for (std::size_t super = 0; super < 80; ++super) {
    if (super % 17 == 0) {
      std::fill_n(source_words.begin() + super * kSuper / 64, 128,
                  ~std::uint64_t{0});
    } else {
      source_words[super * kSuper / 64] = 0xffff;
    }
  }
  source_words.back() = ~std::uint64_t{0};
  const std::vector<std::uint64_t> destination_words(
      (kDestinationSize + 63) / 64, 0x5555555555555555);
  const WordAlignedCompressed source(source_words, kSourceSize);
  WordAlignedCompressed destination(destination_words, kDestinationSize);
  const pixie::RankSelectSupport<> source_reference(source_words, kSourceSize);
  const pixie::RankSelectSupport<> destination_reference(destination_words,
                                                         kDestinationSize);
  const auto original_bytes = destination.memory_usage_bytes();
  constexpr std::array<std::size_t, 10> boundaries{
      0,           1,
      63,          64,
      511,         512,
      1024,        kDestinationSize,
      kSourceSize, std::numeric_limits<std::size_t>::max()};
  const std::array<std::size_t, 10> ranks{
      0,
      1,
      4095,
      4096,
      4097,
      source_reference.rank(kSourceSize),
      source_reference.rank0(kSourceSize),
      destination_reference.rank(kDestinationSize),
      destination_reference.rank0(kDestinationSize),
      std::numeric_limits<std::size_t>::max()};

  struct CopyBudget {
    explicit CopyBudget(std::size_t count) {
      WordAlignedMetadataStorage::copies_before_failure = count;
    }
    ~CopyBudget() {
      WordAlignedMetadataStorage::copies_before_failure =
          std::numeric_limits<std::size_t>::max();
    }
  };
  std::size_t failures = 0;
  bool succeeded = false;
  // Fail progressively later copies, including after some metadata has already
  // been duplicated. Stop when the entire assignment can complete.
  for (std::size_t limit = 0; limit < 64; ++limit) {
    SCOPED_TRACE(limit);
    try {
      const CopyBudget budget(limit);
      destination = source;
      succeeded = true;
    } catch (const std::bad_alloc&) {
      ++failures;
      expect_same_queries(destination, destination_reference, boundaries,
                          ranks);
      EXPECT_EQ(destination.memory_usage_bytes(), original_bytes);
    }
    expect_same_queries(source, source_reference, boundaries, ranks);
    if (succeeded) {
      expect_same_queries(destination, source_reference, boundaries, ranks);
      break;
    }
  }
  EXPECT_GT(failures, 1u);
  EXPECT_TRUE(succeeded);
}

TEST(CompressedRankSelectTest, ContiguousAndGappedWideIntervals) {
  constexpr std::size_t kSuper = 16384;
  constexpr std::size_t kSize = 600 * kSuper + 17;
  for (const bool gaps : {false, true}) {
    for (const bool invert : {false, true}) {
      std::vector<std::uint64_t> words((kSize + 63) / 64, 0);
      std::vector<std::size_t> positions;
      for (std::size_t super = 0; super < 600; ++super) {
        // The first wide interval is contiguous. Later ones may contain gaps.
        if (gaps && super >= 300 && super % 5 == 0) {
          continue;
        }
        words[super * kSuper / 64] = 0xffff;
        for (std::size_t bit = 0; bit < 16; ++bit) {
          positions.push_back(super * kSuper + bit);
        }
      }
      words.back() = ~std::uint64_t{0};
      for (std::size_t bit = 0; bit < 17; ++bit) {
        positions.push_back(600 * kSuper + bit);
      }
      if (invert) {
        for (auto& word : words) {
          word = ~word;
        }
      }
      const pixie::RankSelectSupportCompressed<> support(words, kSize);
      const pixie::RankSelectSupport<> reference(words, kSize);
      for (std::size_t i = 0; i < positions.size(); ++i) {
        EXPECT_EQ(invert ? support.select0(i + 1) : support.select(i + 1),
                  positions[i]);
        EXPECT_EQ(support.rank(positions[i]), invert ? positions[i] - i : i);
      }
      EXPECT_EQ(invert ? support.select0(positions.size() + 1)
                       : support.select(positions.size() + 1),
                kSize);
      const auto total =
          invert ? reference.rank(kSize) : reference.rank0(kSize);
      for (const auto rank : {std::size_t{1}, std::size_t{4096},
                              std::size_t{4097}, total, total + 1}) {
        EXPECT_EQ(invert ? support.select(rank) : support.select0(rank),
                  invert ? reference.select(rank) : reference.select0(rank));
      }
    }
  }
}

TYPED_TEST(RankSelectSpecificationTest, DefaultSamplingOnSparsePartialSource) {
  constexpr std::size_t kSize = (1 << 22) + 17;
  std::mt19937_64 rng(42);
  for (const bool invert : {false, true}) {
    std::vector<std::uint64_t> words((kSize + 63) / 64, 0);
    std::vector<std::size_t> positions;
    for (std::size_t position = 0; position < kSize; ++position) {
      if (rng() % 1024 == 0 || position == kSize - 1) {
        words[position / 64] |= std::uint64_t{1} << (position % 64);
        positions.push_back(position);
      }
    }
    if (invert) {
      for (auto& word : words) {
        word = ~word;
      }
    }
    const TypeParam support(words, kSize);
    for (std::size_t i = 0; i < positions.size(); ++i) {
      EXPECT_EQ(invert ? support.select0(i + 1) : support.select(i + 1),
                expected_select(support, invert, i + 1, positions[i]));
      const auto expected = invert ? positions[i] - i : i;
      EXPECT_EQ(support.rank(positions[i]), expected);
    }
    EXPECT_EQ(invert ? support.select0(positions.size() + 1)
                     : support.select(positions.size() + 1),
              kSize);
  }
}

TEST(CompressedRankSelectTest, WideDirectoryValidationIsTransactional) {
  using Support =
      pixie::RankSelectSupportCompressed<pixie::AlignedStorage, 8, 4>;
  constexpr std::size_t kSuper = 16384;
  constexpr std::size_t kSize = 8 * kSuper + 17;
  constexpr std::array<std::size_t, 4> positions{
      3, 2 * kSuper + 1, 3 * kSuper + 65, 5 * kSuper + 17};
  std::vector<std::uint64_t> words((kSize + 63) / 64);
  for (const auto position : positions) {
    words[position / 64] |= std::uint64_t{1} << (position % 64);
  }
  const Support original(words, kSize, Support::SelectSupport::kSelect1);
  pixie::VectorOutputSink output;
  pixie::BinaryWriter writer(output);
  original.serialize(writer);
  writer.finish();
  const auto valid = output.take();

  for (const auto validation : {pixie::DeserializationValidation::kQuick,
                                pixie::DeserializationValidation::kFull}) {
    pixie::BinaryReader reader(valid);
    const auto restored = Support::deserialize(reader, words, validation);
    EXPECT_TRUE(reader.empty());
    EXPECT_EQ(restored.rank(kSize), positions.size());
    for (std::size_t i = 0; i < positions.size(); ++i) {
      EXPECT_EQ(restored.select(i + 1), positions[i]);
    }
  }

  pixie::BinaryReader layout(valid);
  constexpr auto kWord = sizeof(std::uint64_t);
  layout.skip(8 * kWord);  // Frame header, sample parameters and dimensions.
  const auto skip_array = [&](std::size_t entry_bytes) {
    const auto count = layout.read_size();
    const auto start = layout.position();
    layout.skip(count * entry_bytes);
    return start;
  };
  const auto ranks = layout.position();
  const auto rank_count = layout.read_size();
  const auto rank_words = layout.position();
  layout.skip(rank_count * kWord);
  const auto prediction = layout.position();
  EXPECT_EQ(layout.read_u64(), 0u);  // Superblock samples, without prediction.
  const auto shape = layout.position();
  ASSERT_EQ(layout.read_u64(), 2u);  // Wide prefix.
  const auto sample_words = skip_array(kWord);
  skip_array(kWord);      // Primary sample offsets.
  skip_array(2 * kWord);  // Wide bitmap.
  layout.skip(3 * kWord);
  skip_array(kWord);  // Predicted position samples.
  const auto occupied_words = skip_array(kWord);
  skip_array(kWord);  // Occupied superblock offsets.
  ASSERT_EQ(layout.read_size(), 1u);
  const auto wide_begin = layout.position();
  ASSERT_EQ(layout.read_size(), 0u);
  ASSERT_EQ(layout.read_size(), positions.size());
  const auto endpoints = skip_array(sizeof(std::uint16_t));

  const auto expect_rejected = [](std::span<const std::byte> bytes,
                                  std::span<const std::uint64_t> source) {
    for (const auto validation : {pixie::DeserializationValidation::kQuick,
                                  pixie::DeserializationValidation::kFull}) {
      pixie::BinaryReader reader(bytes);
      EXPECT_THROW((void)Support::deserialize(reader, source, validation),
                   std::invalid_argument);
      EXPECT_EQ(reader.position(), 0u);
    }
  };
  auto extra_rank_word = valid;
  extra_rank_word.insert(extra_rank_word.begin() + ranks + kWord, kWord,
                         std::byte{0});
  overwrite_u64(extra_rank_word, 2 * kWord, extra_rank_word.size());
  overwrite_u64(extra_rank_word, ranks, rank_count + 1);
  expect_rejected(extra_rank_word, words);

  const std::pair<std::size_t, std::uint64_t> corruptions[] = {
      {rank_words + 8 * kWord, 0},  // Second block loses its global prefix.
      {prediction, 2},              // Invalid prediction marker.
      {shape, 4},                   // Unknown directory shape.
      {shape, 1},                   // Narrow shape with a wide entry.
      {wide_begin, 1},              // Directory skips the first endpoint.
      {wide_begin + kWord, 0},      // Empty wide interval.
      {wide_begin + kWord, positions.size() - 1},  // Unclaimed endpoint.
      {wide_begin + kWord, positions.size() + 1},  // Missing final endpoint.
      {sample_words, 1},    // Sample selects an empty block.
      {occupied_words, 1},  // Occupied list starts in a gap.
  };
  for (const auto& [offset, value] : corruptions) {
    SCOPED_TRACE(offset);
    auto invalid = valid;
    overwrite_u64(invalid, offset, value);
    expect_rejected(invalid, words);
  }
  auto invalid_endpoint = valid;
  invalid_endpoint[endpoints] ^= std::byte{1};
  expect_rejected(invalid_endpoint, words);

  std::vector<std::uint64_t> narrow_words(words.size());
  narrow_words.back() = 0b10101;  // A nonuniform partial final superblock.
  const Support narrow(narrow_words, kSize, Support::SelectSupport::kSelect1);
  pixie::VectorOutputSink narrow_output;
  pixie::BinaryWriter narrow_writer(narrow_output);
  narrow.serialize(narrow_writer);
  narrow_writer.finish();
  auto false_homogeneous = narrow_output.take();
  pixie::BinaryReader narrow_shape{
      std::span<const std::byte>(false_homogeneous).subspan(shape)};
  ASSERT_EQ(narrow_shape.read_u64(), 1u);
  overwrite_u64(false_homogeneous, shape, 3);
  expect_rejected(false_homogeneous, narrow_words);
}

TEST(CompressedRankSelectTest, BitmapLookupOnNoncontiguousMixedSource) {
  constexpr std::size_t kBits = 521 * 16384 + 19;
  std::vector<std::uint64_t> words((kBits + 63) / 64);
  std::mt19937_64 random(81);
  for (std::size_t i = 0; i < words.size(); ++i) {
    const auto super = i / 256;
    words[i] = super % 65 == 0 ? random()
               : super % 5 == 0
                   ? 0
                   : (i % 16 == 0 ? std::uint64_t{1} << (random() % 64) : 0);
  }
  for (bool complement : {false, true}) {
    if (complement) {
      for (auto& word : words) {
        word = ~word;
      }
    }
    const pixie::RankSelectSupport<> reference(words, kBits);
    const pixie::RankSelectSupportCompressed<> support(words, kBits);
    for (unsigned trial = 0; trial < 20000; ++trial) {
      const auto position = random() % (kBits + 1);
      const auto one = 1 + random() % reference.rank(kBits);
      const auto zero = 1 + random() % reference.rank0(kBits);
      EXPECT_EQ(support.rank(position), reference.rank(position));
      EXPECT_EQ(support.rank0(position), reference.rank0(position));
      EXPECT_EQ(support.select(one), reference.select(one));
      EXPECT_EQ(support.select0(zero), reference.select0(zero));
    }
  }
}

TEST(CompressedRankSelectTest, DenseSamplesCrossLongGapsAndPartialTail) {
  constexpr std::size_t super = 16384;
  constexpr std::size_t sample = 4096;
  constexpr std::size_t size = 36 * super + 37;
  std::vector<std::uint64_t> words((size + 63) / 64);
  for (std::size_t block : {0u, 1u, 18u, 19u, 20u, 35u}) {
    std::fill_n(words.begin() + block * super / 64, super / 64,
                0x5555555555555555ull);
  }
  words.back() = 0xaaaaaaaaaaaaaaaaull;

  // The selected population is dense enough to enable position prediction.
  // Some consecutive samples span gaps where prediction must fall back.
  for (bool zero : {false, true}) {
    SCOPED_TRACE(zero);
    const pixie::RankSelectSupport<> reference(words, size);
    const pixie::RankSelectSupportCompressed<> index(words, size);
    const auto population = zero ? reference.rank0(size) : reference.rank(size);
    const auto check = [&](std::size_t rank) {
      const auto expected =
          zero ? reference.select0(rank) : reference.select(rank);
      EXPECT_EQ(zero ? index.select0(rank) : index.select(rank), expected)
          << "rank=" << rank;
    };
    for (std::size_t boundary = sample; boundary < population;
         boundary += sample) {
      check(boundary - 1);
      check(boundary);
      check(boundary + 1);
    }
    check(1);
    check(population);
    check(population + 1);
    for (auto& word : words) {
      word = ~word;
    }
  }
}

template <class Samples>
class MonotoneSampleEncodingTest : public testing::Test {};
using MonotoneSampleImplementations = testing::Types<
    pixie::detail::compressed::BlockedMonotoneSamples<>,
    pixie::detail::compressed::PositionSamples<>,
    pixie::detail::compressed::BlockedMonotoneSamples<
        WordAlignedMetadataStorage>,
    pixie::detail::compressed::PositionSamples<WordAlignedMetadataStorage>>;
TYPED_TEST_SUITE(MonotoneSampleEncodingTest, MonotoneSampleImplementations);

TYPED_TEST(MonotoneSampleEncodingTest,
           RepeatedValuesWideOffsetsAndPartialGroups) {
  for (const auto step : {std::uint64_t{0}, std::uint64_t{1}, std::uint64_t{32},
                          std::uint64_t{1} << 40}) {
    std::vector<std::uint64_t> values;
    for (std::size_t i = 0; i < 99; ++i) {
      values.push_back((std::uint64_t{1} << 48) + (i / 3) * step);
    }
    const TypeParam samples(values);
    for (std::size_t i = 0; i < values.size(); ++i) {
      EXPECT_EQ(samples[i], values[i]);
      if constexpr (requires { samples.bounds(i); }) {
        if (i + 1 < values.size()) {
          EXPECT_EQ(samples.bounds(i),
                    std::make_pair(values[i], values[i + 1]));
        }
      }
    }
  }
  const std::array<std::uint64_t, 3> extremes{
      0, 0, std::numeric_limits<std::uint64_t>::max()};
  const TypeParam samples(extremes);
  for (std::size_t i = 0; i < extremes.size(); ++i) {
    EXPECT_EQ(samples[i], extremes[i]);
    if constexpr (requires { samples.bounds(i); }) {
      if (i + 1 < extremes.size()) {
        EXPECT_EQ(samples.bounds(i),
                  std::make_pair(extremes[i], extremes[i + 1]));
      }
    }
  }
  const std::array<std::uint64_t, 2> descending{1, 0};
  EXPECT_THROW((TypeParam(descending)), std::invalid_argument);
}

TYPED_TEST(MonotoneSampleEncodingTest, EveryLowWidthAndCrossWordOffset) {
  for (unsigned width = 0; width <= 59; ++width) {
    std::array<std::uint64_t, 32> values{};
    const auto maximum = width == 0 ? 31 : (std::uint64_t{32} << (width - 1));
    for (std::size_t i = 0; i < values.size(); ++i) {
      // Division before multiplication keeps full-width synthetic values valid.
      values[i] = (maximum / 31) * i;
    }
    values.back() = maximum;
    const TypeParam samples(values);
    for (std::size_t i = 0; i < values.size(); ++i) {
      EXPECT_EQ(samples[i], values[i]) << "low width=" << width;
      if constexpr (requires { samples.bounds(i); }) {
        if (i + 1 < values.size()) {
          EXPECT_EQ(samples.bounds(i), std::make_pair(values[i], values[i + 1]))
              << "low width=" << width;
        }
      }
    }
  }
}

template <class Support>
void check_full_sampling_endpoint() {
  // A clipped endpoint of 65,536 needs 17 bits even though local search keys
  // often fit in 16. Force cold localization in both select directions.
  constexpr std::size_t kSize = 65536 + 17;
  for (const bool invert : {false, true}) {
    const std::vector<std::uint64_t> words((kSize + 63) / 64,
                                           invert ? 0 : ~std::uint64_t{0});
    const Support support(words, kSize);
    for (const auto rank :
         {std::size_t{1}, std::size_t{16384}, std::size_t{32768},
          std::size_t{65535}, std::size_t{65536}, kSize}) {
      EXPECT_EQ(invert ? support.select0(rank) : support.select(rank),
                rank - 1);
    }
  }
}

TEST(CompressedRankSelectTest, WideEndpointAtFullSamplingInterval) {
  check_full_sampling_endpoint<
      pixie::RankSelectSupportCompressed<pixie::AlignedStorage, 65536, 1>>();
}

TEST(CompressedRankSelectTest, UnsignedPackedEndpointGroups) {
  constexpr std::size_t kSuper = 16384;
  constexpr std::size_t kSize = 65 * kSuper;
  using Support =
      pixie::RankSelectSupportCompressed<pixie::AlignedStorage, 65536, 1>;
  for (const bool invert : {false, true}) {
    std::vector<std::uint64_t> words(kSize / 64, 0);
    for (std::size_t super = 0; super < 65; ++super) {
      std::fill_n(words.begin() + super * kSuper / 64, 16, ~std::uint64_t{0});
    }
    if (invert) {
      for (auto& word : words) {
        word = ~word;
      }
    }
    const Support support(words, kSize);
    // Cross both vector groups, the unsigned sign bit, and the coarse-sample
    // boundary. The last interval has just one occupied superblock.
    for (const std::size_t rank : {1u, 1024u, 16384u, 32767u, 32768u, 32769u,
                                   65535u, 65536u, 65537u, 66560u}) {
      const auto expected = (rank - 1) / 1024 * kSuper + (rank - 1) % 1024;
      EXPECT_EQ(invert ? support.select0(rank) : support.select(rank),
                expected);
    }
  }
}

TEST(CompressedRankSelectTest, WideDirectoriesWith32And64BitEndpoints) {
  constexpr std::size_t kSuper = 16384;
  // More than two SIMD groups of either endpoint width, plus a partial tail.
  // Large sampling intervals select wider endpoint types without huge inputs.
  for (const std::size_t stride : {1u, 2u}) {
    const std::size_t size = 35 * stride * kSuper + 37;
    std::vector<std::uint64_t> words((size + 63) / 64);
    std::vector<std::size_t> positions;
    for (std::size_t super = 0; super < 35; ++super) {
      for (std::size_t bit = 0; bit < 4096; ++bit) {
        const auto position = super * stride * kSuper + 1023 + bit;
        words[position / 64] |= std::uint64_t{1} << (position % 64);
        positions.push_back(position);
      }
    }
    words.back() =
        ~std::uint64_t{0};  // Dirty padding must not enter the index.
    for (std::size_t bit = size - 37; bit < size; ++bit) {
      positions.push_back(bit);
    }
    for (const bool zero : {false, true}) {
      const auto check = [&]<std::size_t Frequency>() {
        const pixie::RankSelectSupportCompressed<pixie::AlignedStorage,
                                                 Frequency, 1>
            support(words, size);
        for (std::size_t i = 0; i < positions.size(); ++i) {
          ASSERT_EQ(zero ? support.select0(i + 1) : support.select(i + 1),
                    positions[i])
              << "frequency=" << Frequency << " zero=" << zero
              << " stride=" << stride << " rank=" << i + 1;
          ASSERT_EQ(
              zero ? support.rank0(positions[i]) : support.rank(positions[i]),
              i);
        }
        EXPECT_EQ(zero ? support.select0(positions.size() + 1)
                       : support.select(positions.size() + 1),
                  size);
      };
      check.operator()<std::size_t{1} << 17>();
      check.operator()<std::size_t{1} << 33>();
      for (auto& word : words) {
        word = ~word;
      }
    }
  }
}

TEST(CompressedRankSelectTest, HomogeneousSamplesSkipGapsAndHandlePartialTail) {
  constexpr std::size_t kSuper = 16384;
  constexpr std::size_t kSize = 80 * kSuper + 37;
  std::vector<std::uint64_t> words((kSize + 63) / 64, 0);
  for (const auto super : {0u, 40u, 79u}) {
    std::fill_n(words.begin() + super * kSuper / 64, kSuper / 64,
                ~std::uint64_t{0});
  }
  words.back() = ~std::uint64_t{0};
  const pixie::RankSelectSupportCompressed<> support(words, kSize);
  const pixie::RankSelectSupport<> reference(words, kSize);
  std::mt19937_64 rng(42);
  for (unsigned i = 0; i < 10000; ++i) {
    const auto one_rank = 1 + rng() % reference.rank(kSize);
    const auto zero_rank = 1 + rng() % reference.rank0(kSize);
    EXPECT_EQ(support.select(one_rank), reference.select(one_rank));
    EXPECT_EQ(support.select0(zero_rank), reference.select0(zero_rank));
  }
  EXPECT_EQ(support.select(reference.rank(kSize)), kSize - 1);
  EXPECT_EQ(support.select(reference.rank(kSize) + 1), kSize);
}

TYPED_TEST(RankSelectSpecificationTest, WideEndpointGroupsAndPartialTails) {
  constexpr std::size_t kSuper = 16384;
  for (const auto count : {31u, 32u, 33u, 63u, 64u, 65u}) {
    for (const bool gaps : {false, true}) {
      const std::size_t stride = gaps ? 2 : 1;
      const auto size = (count * stride + 5) * kSuper + 13;
      std::vector<std::uint64_t> words((size + 63) / 64, 0);
      std::vector<std::size_t> positions;
      for (std::size_t i = 0; i < count; ++i) {
        const auto position = (3 + i * stride) * kSuper + (i % 32) * 512 + 1;
        words[position / 64] |= std::uint64_t{1} << (position % 64);
        positions.push_back(position);
      }
      for (const bool invert : {false, true}) {
        const TypeParam support(words, size);
        const pixie::RankSelectSupport<> reference(words, size);
        for (std::size_t i = 0; i < count; ++i) {
          EXPECT_EQ(invert ? support.select0(i + 1) : support.select(i + 1),
                    expected_select(support, invert, i + 1, positions[i]));
        }
        std::mt19937_64 rng(42);
        for (unsigned i = 0; i < 256; ++i) {
          const auto rank = 1 + rng() % (size - count);
          EXPECT_EQ(invert ? support.select(rank) : support.select0(rank),
                    expected_select(support, !invert, rank,
                                    invert ? reference.select(rank)
                                           : reference.select0(rank)));
        }
        for (auto& word : words) {
          word = ~word;
        }
      }
    }
  }
}

TYPED_TEST(RankSelectSpecificationTest, MixedWideDirectoryWithNarrowTail) {
  constexpr std::size_t kSuper = 16384;
  constexpr std::size_t kSize = 80 * kSuper + 37;
  std::vector<std::uint64_t> words((kSize + 63) / 64, 0);
  for (const auto super : {0u, 40u, 79u}) {
    std::fill_n(words.begin() + super * kSuper / 64, kSuper / 64,
                ~std::uint64_t{0});
  }
  // Force mixed populations so construction cannot use the whole-index
  // homogeneous shortcut. Both wide samples cross an empty gap.
  words[3] &= ~(std::uint64_t{1} << 17);
  const TypeParam support(words, kSize);
  const pixie::RankSelectSupport<> reference(words, kSize);
  for (std::size_t rank = 1; rank <= 3 * kSuper; ++rank) {
    if (rank % 4096 <= 1 || rank % 4096 == 4095) {
      EXPECT_EQ(support.select(rank), reference.select(rank));
    }
  }
  std::mt19937_64 rng(42);
  for (unsigned i = 0; i < 1024; ++i) {
    const auto rank = 1 + rng() % (kSize - 3 * kSuper);
    EXPECT_EQ(support.select0(rank),
              expected_select(support, true, rank, reference.select0(rank)));
  }
  EXPECT_EQ(support.select(3 * kSuper + 1), kSize);
}

TEST(CompressedRankSelectTest, PackedPrefixKernelsMatchBlockBoundaries) {
  std::mt19937_64 random(817);
  for (const std::size_t valid : {511u, 512u, 513u, 16383u, 16384u}) {
    for (unsigned round = 0; round < 8; ++round) {
      std::array<std::uint64_t, 8> record{};
      std::array<std::uint64_t, 33> ones{};
      for (std::size_t block = 0; block < 32; ++block) {
        ones[block + 1] = ones[block];
        for (std::size_t lane = 0; lane < 8; ++lane) {
          const auto position = block * 512 + lane * 64;
          if (position >= valid) {
            break;
          }
          const auto word = round == 0   ? std::uint64_t{0}
                            : round == 1 ? ~std::uint64_t{0}
                                         : random();
          ones[block + 1] +=
              std::popcount(word & ::first_bits_mask(std::min<std::size_t>(
                                       64, valid - position)));
        }
        const auto bit = block * 14;
        const auto prefix = ones[block + 1] & 0x3fff;
        record[1 + bit / 64] |= prefix << (bit % 64);
        if (bit % 64 + 14 > 64) {
          record[2 + bit / 64] |= prefix >> (64 - bit % 64);
        }
      }
      // Both kernels exclude homogeneous blocks and their terminal aliases.
      if (ones.back() == 0 || ones.back() == valid) {
        continue;
      }
      const auto check = [&]<bool Zero>() {
        const auto prefix = [&](std::size_t boundary) {
          return Zero ? std::min(boundary * 512, valid) - ones[boundary]
                      : ones[boundary];
        };
        std::size_t block = 0;
        for (std::uint64_t rank = 1; rank <= prefix(32); ++rank) {
          while (prefix(block + 1) < rank) {
            ++block;
          }
          const pixie::detail::compressed::PackedPrefixLocation expected{
              static_cast<std::uint32_t>(block),
              static_cast<std::uint32_t>(prefix(block)),
              static_cast<std::uint32_t>(prefix(block + 1))};
          bool used_scalar = false;
          const auto selected =
              pixie::detail::compressed::packed_prefix_search<Zero>(
                  record.data(), rank, valid, [&] {
                    used_scalar = true;
                    return expected;
                  });
          ASSERT_EQ(selected.basic, expected.basic);
          ASSERT_EQ(selected.before, expected.before);
          ASSERT_EQ(selected.after, expected.after);
          const auto multishift =
              pixie::experimental::packed_prefix_search_multishift<Zero>(
                  record.data(), rank, valid);
          ASSERT_NE(used_scalar, multishift.has_value());
          if (multishift) {
            ASSERT_EQ(multishift->basic, expected.basic);
            ASSERT_EQ(multishift->before, expected.before);
            ASSERT_EQ(multishift->after, expected.after);
          }
        }
      };
      check.template operator()<false>();
      check.template operator()<true>();
    }
  }
}

TEST(CompressedRankSelectTest, LoadedBlockHandlesEmptyAndFullWordLanes) {
  std::array<std::uint64_t, 8> words{};
  constexpr std::array<unsigned, 8> counts{0, 1, 2, 7, 31, 32, 63, 64};
  for (std::size_t i = 0; i < words.size(); ++i) {
    words[i] = ::first_bits_mask(counts[i]);
  }
  for (unsigned round = 0; round < 2; ++round) {
    std::size_t ones = 0;
    std::size_t zeros = 0;
    for (std::size_t position = 0; position < 512; ++position) {
      if ((words[position / 64] >> (position % 64)) & 1) {
        EXPECT_EQ(::pixie::detail::compressed::select_loaded_block<false>(
                      words.data(), ones++),
                  position);
      } else {
        EXPECT_EQ(::pixie::detail::compressed::select_loaded_block<true>(
                      words.data(), zeros++),
                  position);
      }
    }
    for (auto& word : words) {
      word = ~word;
    }
  }
}

TEST(CompressedRankSelectTest,
     MetadataSearchHandlesAbsentKeysAndUnsignedLimits) {
  const auto check = []<class Endpoint>() {
    constexpr std::size_t kLanes = 64 / sizeof(Endpoint);
    constexpr auto kMaximum = std::numeric_limits<Endpoint>::max();
    constexpr std::uint64_t kSign =
        std::uint64_t{1} << (std::numeric_limits<Endpoint>::digits - 1);
    for (const auto count :
         {std::size_t{0}, std::size_t{1}, kLanes - 1, kLanes, kLanes + 1,
          2 * kLanes - 1, 2 * kLanes, 2 * kLanes + 1, 3 * kLanes + 1}) {
      // A one-element offset exercises unaligned loads. The allocation ends
      // immediately after the logical array so ASan catches full tail loads.
      std::vector<Endpoint> storage(count + 1);
      auto* endpoints = storage.data() + 1;
      for (std::size_t i = 0; i < count; ++i) {
        endpoints[i] = i < 10   ? static_cast<Endpoint>(i / 3)
                       : i < 30 ? static_cast<Endpoint>(kSign + i / 3)
                                : kMaximum;
      }
      for (const std::uint64_t key :
           {std::uint64_t{0}, std::uint64_t{1}, std::uint64_t{4}, kSign - 1,
            kSign, kSign + 1, std::uint64_t{kMaximum}}) {
        const auto expected = [&](std::size_t size) {
          return static_cast<std::size_t>(
              std::lower_bound(endpoints, endpoints + size, key) - endpoints);
        };
        EXPECT_EQ(pixie::detail::compressed::first_metadata_ge(
                      endpoints, std::min(count, kLanes), key),
                  expected(std::min(count, kLanes)));
        EXPECT_EQ(pixie::detail::compressed::grouped_lower_bound(endpoints,
                                                                 count, key),
                  expected(count));
      }
    }
  };
  check.operator()<std::uint16_t>();
  check.operator()<std::uint32_t>();
  check.operator()<std::uint64_t>();
}

TEST(RankSelectSupportTest, DefaultConstructedIndexIsEmpty) {
  const pixie::RankSelectSupport<> support;
  expect_empty_disabled_index(support);
}

TEST(RankSelectSupportTest, OneCountHintsForEnabledDirections) {
  using Support = pixie::RankSelectSupport<>;
  using Mode = Support::SelectSupport;
  const std::array<std::uint64_t, 1> words{0b1100010110010110};
  const Support reference(words, 16);
  const Support hinted(words, 16, Mode::kBoth, 8);
  constexpr std::array<std::size_t, 3> boundaries{0, 16, 100};
  constexpr std::array<std::size_t, 4> ranks{0, 1, 8, 9};
  expect_same_queries(hinted, reference, boundaries, ranks);
  EXPECT_THROW((Support(words, 16, Mode::kBoth, 17)), std::invalid_argument);

  const std::vector<std::uint64_t> zeros(512, 0);
  const Support zero_reference(zeros, zeros.size() * 64, Mode::kSelect0);
  const Support hinted_zeros(zeros, zeros.size() * 64, Mode::kSelect0, 0);
  constexpr std::array<std::size_t, 3> large_boundaries{0, 16384, 32768};
  constexpr std::array<std::size_t, 5> large_ranks{0, 1, 16384, 16385, 32768};
  expect_same_queries(hinted_zeros, zero_reference, large_boundaries,
                      large_ranks);
}

TEST(RankSelectSupportTest, ThrowsWhenOneCountHintUnderestimatesSamples) {
  using Support = pixie::RankSelectSupport<>;
  const std::vector<std::uint64_t> ones(512, ~std::uint64_t{0});
  EXPECT_THROW(
      (Support(ones, ones.size() * 64, Support::SelectSupport::kSelect1, 0)),
      std::invalid_argument);
}

TEST(RankSelectSupportTest, AcceptsStorageSourceWithoutCopying) {
  pixie::AlignedStorage source(64);
  source.writable_words64()[0] = 0b101101;
  const pixie::RankSelectSupport<> support(source, 6);

  EXPECT_EQ(support.rank(6), 4u);
  EXPECT_EQ(support.select(4), 5u);
  source.writable_words64()[0] = 0b000001;
  EXPECT_EQ(support[2], 0);
}

TEST(RankSelectSupportTest, AcceptsPartialWordAlignedStorageSource) {
  const std::array bytes{std::byte{1}};
  pixie::AlignedStorage storage{std::span<const std::byte>(bytes)};

  const pixie::RankSelectSupport support(storage, 1);

  EXPECT_EQ(support.size(), 1u);
  EXPECT_EQ(support.rank(1), 1u);
  EXPECT_EQ(support.select(1), 0u);

  const pixie::RankSelectSupport clamped(storage, 65);
  EXPECT_EQ(clamped.size(), 8u);
}

TEST(RankSelectSupportTest, OwningMetadataDeserializationRoundTrips) {
  constexpr std::size_t kBitCount = 4097;
  std::vector<std::uint64_t> words((kBitCount + 63) / 64);
  std::mt19937_64 rng(20260718);
  for (std::uint64_t& word : words) {
    word = rng();
  }

  const pixie::RankSelectSupport<> original(words, kBitCount);
  pixie::VectorOutputSink output;
  pixie::BinaryWriter writer(output);
  original.serialize(writer);
  writer.finish();
  std::vector<std::byte> artifact = output.take();
  pixie::BinaryReader reader(artifact);
  const pixie::RankSelectSupport<> restored =
      pixie::RankSelectSupport<>::deserialize(reader, words);
  EXPECT_TRUE(reader.empty());

  artifact.clear();
  artifact.shrink_to_fit();
  for (std::size_t position = 0; position <= kBitCount; ++position) {
    EXPECT_EQ(restored.rank(position), original.rank(position));
    EXPECT_EQ(restored.rank0(position), original.rank0(position));
  }
  const std::size_t ones = original.rank(kBitCount);
  const std::size_t zeros = original.rank0(kBitCount);
  for (std::size_t rank = 1; rank <= ones + 1; ++rank) {
    EXPECT_EQ(restored.select(rank), original.select(rank));
  }
  for (std::size_t rank = 1; rank <= zeros + 1; ++rank) {
    EXPECT_EQ(restored.select0(rank), original.select0(rank));
  }
}

TEST(RankSelectSupportTest, SerializesOnlySimdRoundedBasicBlockMetadata) {
  constexpr std::array<std::size_t, 6> bit_counts = {
      0, 1, 32 * 512, 32 * 512 + 1, 65536, 65537};
  for (const std::size_t bit_count : bit_counts) {
    SCOPED_TRACE(bit_count);
    const std::vector<std::uint64_t> words((bit_count + 63) / 64);
    const pixie::RankSelectSupport<> support(
        words, bit_count, pixie::RankSelectSupport<>::SelectSupport::kNone);
    pixie::VectorOutputSink output;
    pixie::BinaryWriter writer(output);
    support.serialize(writer);
    writer.finish();
    const std::vector<std::byte> artifact = output.take();
    const RankSelectSampleLayout layout = locate_rank_select_samples(artifact);
    const std::size_t data_superblocks =
        bit_count == 0 ? 0 : 1 + (bit_count - 1) / 65536;
    const std::size_t data_basicblocks =
        bit_count == 0 ? 0 : 1 + (bit_count - 1) / 512;
    const std::size_t stored_basicblocks = (data_basicblocks + 31) / 32 * 32;
    EXPECT_EQ(layout.super_bytes,
              (data_superblocks + 1) * sizeof(std::uint64_t));
    EXPECT_EQ(layout.basic_bytes, stored_basicblocks * sizeof(std::uint16_t));
    EXPECT_EQ(layout.sample_bytes, 0u);
  }
}

TEST(RankSelectSupportTest, QuickAndFullValidationAcceptValidMetadata) {
  constexpr std::size_t kBitCount = 65537;
  std::vector<std::uint64_t> words((kBitCount + 63) / 64);
  std::mt19937_64 rng(20260816);
  for (std::uint64_t& word : words) {
    word = rng();
  }
  const pixie::RankSelectSupport<> original(words, kBitCount);
  pixie::VectorOutputSink output;
  pixie::BinaryWriter writer(output);
  original.serialize(writer);
  writer.finish();
  const std::vector<std::byte> artifact = output.take();

  for (const auto validation : {pixie::DeserializationValidation::kQuick,
                                pixie::DeserializationValidation::kFull}) {
    pixie::BinaryReader reader(artifact);
    const auto restored =
        pixie::RankSelectSupport<>::deserialize(reader, words, validation);
    EXPECT_TRUE(reader.empty());
    EXPECT_EQ(restored.rank(kBitCount), original.rank(kBitCount));
  }
}

TEST(RankSelectSupportTest,
     FullValidationRejectsSourceAndMetadataMismatchesTransactionally) {
  constexpr std::size_t kBitCount = 4097;
  std::vector<std::uint64_t> words((kBitCount + 63) / 64,
                                   0xaaaaaaaaaaaaaaaaULL);
  const pixie::RankSelectSupport<> original(words, kBitCount);
  pixie::VectorOutputSink output;
  pixie::BinaryWriter writer(output);
  original.serialize(writer);
  writer.finish();
  const std::vector<std::byte> valid = output.take();

  std::vector<std::uint64_t> different_words = words;
  different_words[0] ^= 1;
  pixie::BinaryReader quick_reader(valid);
  EXPECT_NO_THROW((void)pixie::RankSelectSupport<>::deserialize(
      quick_reader, different_words, pixie::DeserializationValidation::kQuick));
  EXPECT_TRUE(quick_reader.empty());

  pixie::BinaryReader full_reader(valid);
  EXPECT_THROW((void)pixie::RankSelectSupport<>::deserialize(
                   full_reader, different_words,
                   pixie::DeserializationValidation::kFull),
               std::invalid_argument);
  EXPECT_EQ(full_reader.position(), 0u);

  std::vector<std::byte> bad_rank = valid;
  overwrite_u64(bad_rank, 24 + 2 * sizeof(std::uint64_t),
                original.rank(kBitCount) + 1);
  pixie::BinaryReader metadata_quick_reader(bad_rank);
  EXPECT_NO_THROW((void)pixie::RankSelectSupport<>::deserialize(
      metadata_quick_reader, words, pixie::DeserializationValidation::kQuick));
  EXPECT_TRUE(metadata_quick_reader.empty());

  pixie::BinaryReader metadata_full_reader(bad_rank);
  EXPECT_THROW(
      (void)pixie::RankSelectSupport<>::deserialize(
          metadata_full_reader, words, pixie::DeserializationValidation::kFull),
      std::invalid_argument);
  EXPECT_EQ(metadata_full_reader.position(), 0u);
}

TEST(RankSelectSupportTest, SerializesDirectlyToMappedFile) {
  constexpr std::size_t kBitCount = 1025;
  std::vector<std::uint64_t> words((kBitCount + 63) / 64);
  std::mt19937_64 rng(20260721);
  for (std::uint64_t& word : words) {
    word = rng();
  }
  const pixie::RankSelectSupport<> original(words, kBitCount);
  const auto path = std::filesystem::temp_directory_path() /
                    "pixie_rank_select_serialization_test.bin";
  std::filesystem::remove(path);
  {
    pixie::io::FileOutputSink output(path);
    std::array<std::byte, 13> staging{};
    pixie::BinaryWriter writer(output, staging);
    original.serialize(writer);
    writer.finish();
  }

  pixie::io::MappedFile file(path);
  for (const auto validation : {pixie::DeserializationValidation::kQuick,
                                pixie::DeserializationValidation::kFull}) {
    pixie::BinaryReader reader(file.as_bytes());
    const auto restored =
        pixie::RankSelectSupport<pixie::ReadOnlyStorageView>::deserialize(
            reader, words, validation);
    EXPECT_TRUE(reader.empty());
    for (std::size_t position = 0; position <= kBitCount; position += 17) {
      EXPECT_EQ(restored.rank(position), original.rank(position));
      EXPECT_EQ(restored.rank0(position), original.rank0(position));
    }
  }
  std::filesystem::remove(path);
}

TEST(RankSelectSupportTest,
     DeserializationRejectsOutOfRangeSelectSamplesTransactionally) {
  constexpr std::size_t kBitCount = 4097;
  std::vector<std::uint64_t> words((kBitCount + 63) / 64,
                                   0xaaaaaaaaaaaaaaaaULL);
  const pixie::RankSelectSupport<> original(words, kBitCount);
  pixie::VectorOutputSink output;
  pixie::BinaryWriter writer(output);
  original.serialize(writer);
  writer.finish();
  const std::vector<std::byte> valid = output.take();
  const RankSelectSampleLayout layout = locate_rank_select_samples(valid);
  ASSERT_NE(layout.select1_count, 0u);
  ASSERT_NE(layout.select0_count, 0u);

  const auto expect_rejected = [&](std::size_t sample) {
    std::vector<std::byte> artifact = valid;
    overwrite_u64(artifact,
                  layout.storage_offset + sample * sizeof(std::uint64_t),
                  std::numeric_limits<std::uint64_t>::max());

    for (const auto validation : {pixie::DeserializationValidation::kQuick,
                                  pixie::DeserializationValidation::kFull}) {
      pixie::BinaryReader owning_reader(artifact);
      EXPECT_THROW((void)pixie::RankSelectSupport<>::deserialize(
                       owning_reader, words, validation),
                   std::invalid_argument);
      EXPECT_EQ(owning_reader.position(), 0u);

      pixie::BinaryReader view_reader(artifact);
      EXPECT_THROW(
          (void)
              pixie::RankSelectSupport<pixie::ReadOnlyStorageView>::deserialize(
                  view_reader, words, validation),
          std::invalid_argument);
      EXPECT_EQ(view_reader.position(), 0u);
    }
  };

  expect_rejected(layout.select1_begin);
  expect_rejected(layout.select0_begin);
}

TEST(RankSelectSupportTest,
     DeserializationRejectsMalformedFixedMetadataTransactionally) {
  constexpr std::size_t kBitCount = 4097;
  std::vector<std::uint64_t> words((kBitCount + 63) / 64,
                                   0xaaaaaaaaaaaaaaaaULL);
  const pixie::RankSelectSupport<> original(words, kBitCount);
  pixie::VectorOutputSink output;
  pixie::BinaryWriter writer(output);
  original.serialize(writer);
  writer.finish();
  const std::vector<std::byte> valid = output.take();

  const auto expect_rejected = [&](std::vector<std::byte> artifact) {
    for (const auto validation : {pixie::DeserializationValidation::kQuick,
                                  pixie::DeserializationValidation::kFull}) {
      pixie::BinaryReader reader(artifact);
      EXPECT_THROW((void)pixie::RankSelectSupport<>::deserialize(reader, words,
                                                                 validation),
                   std::invalid_argument);
      EXPECT_EQ(reader.position(), 0u);
    }
  };

  auto bad_padded_size = valid;
  overwrite_u64(bad_padded_size, 24 + sizeof(std::uint64_t), 0);
  expect_rejected(std::move(bad_padded_size));

  auto excessive_rank = valid;
  overwrite_u64(excessive_rank, 24 + 2 * sizeof(std::uint64_t), kBitCount + 1);
  expect_rejected(std::move(excessive_rank));

  auto invalid_select1_begin = valid;
  overwrite_u64(invalid_select1_begin, 24 + 3 * sizeof(std::uint64_t),
                std::numeric_limits<std::uint64_t>::max());
  expect_rejected(std::move(invalid_select1_begin));

  auto missing_select1_samples = valid;
  overwrite_u64(missing_select1_samples, 24 + 4 * sizeof(std::uint64_t), 0);
  expect_rejected(std::move(missing_select1_samples));

  auto invalid_select0_begin = valid;
  overwrite_u64(invalid_select0_begin, 24 + 5 * sizeof(std::uint64_t),
                std::numeric_limits<std::uint64_t>::max());
  expect_rejected(std::move(invalid_select0_begin));

  auto missing_select0_samples = valid;
  overwrite_u64(missing_select0_samples, 24 + 6 * sizeof(std::uint64_t), 0);
  expect_rejected(std::move(missing_select0_samples));

  auto invalid_support = valid;
  overwrite_u32(invalid_support, 24 + 7 * sizeof(std::uint64_t), 4);
  expect_rejected(std::move(invalid_support));

  auto invalid_boolean = valid;
  overwrite_u32(invalid_boolean,
                24 + 7 * sizeof(std::uint64_t) + sizeof(std::uint32_t), 2);
  expect_rejected(std::move(invalid_boolean));

  auto reversed_samples = valid;
  overwrite_u32(reversed_samples,
                24 + 7 * sizeof(std::uint64_t) + sizeof(std::uint32_t), 1);
  expect_rejected(std::move(reversed_samples));
}

TEST(RankSelectSupportTest, FullValidationChecksEverySampleMilestone) {
  constexpr std::size_t kBits = 2 * 65536;
  constexpr auto kWord = sizeof(std::uint64_t);
  const std::vector<std::uint64_t> words(kBits / 64, 0xaaaaaaaaaaaaaaaaULL);
  const pixie::RankSelectSupport<> original(words, kBits);
  pixie::VectorOutputSink output;
  pixie::BinaryWriter writer(output);
  original.serialize(writer);
  writer.finish();
  const auto valid = output.take();
  const auto layout = locate_rank_select_samples(valid);
  ASSERT_GE(layout.select1_count, 4u);
  ASSERT_GE(layout.select0_count, 4u);

  const std::pair<std::size_t, std::uint64_t> changes[] = {
      {layout.storage_offset + (layout.select1_begin + 3) * kWord, 0},
      {layout.storage_offset + (layout.select0_begin + 3) * kWord, 0},
      {24 + 4 * kWord,
       1},  // Keep the initial sample and omit one-select milestones.
      {24 + 6 * kWord,
       1},  // Keep the initial sample and omit zero-select milestones.
  };
  for (const auto& [offset, value] : changes) {
    SCOPED_TRACE(offset);
    auto bad = valid;
    overwrite_u64(bad, offset, value);
    const auto check = [&]<class Support>() {
      pixie::BinaryReader quick(bad), full(bad);
      ASSERT_NO_THROW((void)Support::deserialize(quick, words));
      EXPECT_TRUE(quick.empty());
      EXPECT_THROW((void)Support::deserialize(
                       full, words, pixie::DeserializationValidation::kFull),
                   std::invalid_argument);
      EXPECT_EQ(full.position(), 0u);
    };
    check.template operator()<pixie::RankSelectSupport<>>();
    check.template operator()<pixie::RankSelectSupportView>();
  }

  std::vector<std::byte> unaligned(valid.size() + 1);
  std::ranges::copy(valid, unaligned.begin() + 1);
  pixie::BinaryReader reader(std::span<const std::byte>(unaligned).subspan(1));
  EXPECT_THROW((void)pixie::RankSelectSupportView::deserialize(reader, words),
               std::invalid_argument);
  EXPECT_EQ(reader.position(), 0u);
}

TEST(RankSelectSupportTest, SelectSkipsFourEmptySuperblocks) {
  constexpr std::size_t kPosition = 4 * 65536;
  for (bool zero : {false, true}) {
    const std::uint64_t absent = zero ? UINT64_MAX : 0;
    std::vector<std::uint64_t> words(kPosition / 64 + 1, absent);
    words.back() ^= 1;
    const pixie::RankSelectSupport<> support(words, kPosition + 1);
    EXPECT_EQ(zero ? support.select0(1) : support.select(1), kPosition);
    EXPECT_EQ(zero ? support.select0(2) : support.select(2), kPosition + 1);
  }
}

TEST(CompressedPositionSampleTest, GroupEdgesLowWordCrossingsAndExtremes) {
  for (unsigned width : {0u, 1u, 7u, 13u, 31u, 58u}) {
    std::vector<std::uint64_t> values;
    for (std::size_t i = 0; i < 67; ++i) {
      values.push_back((i / 2) << width);
    }
    values.back() = std::numeric_limits<std::uint64_t>::max();
    const pixie::detail::compressed::PositionSamples<> samples(values);
    for (std::size_t i = 0; i + 1 < values.size(); ++i) {
      EXPECT_EQ(samples.bounds(i), std::make_pair(values[i], values[i + 1]));
    }
  }
}

TEST(CompressedPositionSampleTest, InterleavedBitmapAcrossGroupBoundaries) {
  std::vector<std::uint64_t> values(100);
  for (std::size_t i = 0; i < values.size(); ++i) {
    values[i] = i * 17003;
  }
  const std::array<std::uint64_t, 7> wide{0, 17, 31, 32, 63, 64, 98};
  const pixie::detail::compressed::PositionSamples<> samples(values, wide);
  const pixie::detail::compressed::PositionSamples<> without_bitmap(values);
  using CoarseSamples = pixie::detail::compressed::BitmapMonotoneSamples<
      pixie::detail::compressed::BlockedMonotoneSamples<>>;
  const CoarseSamples coarse(values, wide);
  const CoarseSamples coarse_without_bitmap(values);
  std::size_t next = 0;
  for (std::size_t i = 0; i < values.size(); ++i) {
    EXPECT_EQ(samples[i], values[i]);
    EXPECT_EQ(coarse[i], values[i]);
    EXPECT_FALSE(without_bitmap.wide_entry(i));
    EXPECT_FALSE(coarse_without_bitmap.wide_entry(i));
    EXPECT_EQ(coarse.wide_entry(i), samples.wide_entry(i));
    if (next < wide.size() && i == wide[next]) {
      EXPECT_EQ(samples.wide_entry(i), next++);
    } else {
      EXPECT_FALSE(samples.wide_entry(i));
    }
    if (i + 1 < values.size()) {
      EXPECT_EQ(samples.bounds(i), std::make_pair(values[i], values[i + 1]));
    }
  }
}

template <bool Exhaustive>
void check_skewed_blocks_gaps_and_terminal_samples() {
  constexpr std::size_t kSuperBits = 16384;
  constexpr std::size_t kBits = 80 * kSuperBits + 137;
  constexpr std::array<std::size_t, 10> kPopulations{0,     1,  4095, 0, 0,
                                                     16384, 17, 1024, 0, 8192};
  std::vector<std::uint64_t> words((kBits + 63) / 64);
  for (std::size_t super = 0; super < 81; ++super) {
    const auto count = std::min(kPopulations[super % kPopulations.size()],
                                kBits - super * kSuperBits);
    for (std::size_t bit = 0; bit < count; ++bit) {
      const auto position = super * kSuperBits + bit;
      words[position / 64] |= std::uint64_t{1} << (position % 64);
    }
  }
  // Both trailing empty blocks and a partially occupied last block exercise
  // the terminal sample. Complementing also swaps the skew between directions.
  for (unsigned pattern = 0; pattern < 3; ++pattern) {
    const pixie::RankSelectSupport<> reference(words, kBits);
    const auto check = [&]<std::size_t Frequency>() {
      using Support =
          pixie::RankSelectSupportCompressed<pixie::AlignedStorage, Frequency>;
      const Support support(words, kBits);
      for (const bool zero : {false, true}) {
        const auto rank_at = [&](std::size_t p) {
          return zero ? reference.rank0(p) : reference.rank(p);
        };
        const auto check_rank = [&](std::size_t rank) {
          ASSERT_EQ(zero ? support.select0(rank) : support.select(rank),
                    zero ? reference.select0(rank) : reference.select(rank))
              << "zero=" << zero << " rank=" << rank;
        };
        if constexpr (Exhaustive) {
          for (std::size_t rank = 1; rank <= rank_at(kBits); ++rank) {
            ASSERT_EQ(zero ? support.select0(rank) : support.select(rank),
                      zero ? reference.select0(rank) : reference.select(rank))
                << "zero=" << zero << " rank=" << rank;
          }
        } else {
          check_sample_boundaries(rank_at(kBits), Frequency, check_rank);
          for (std::size_t end = kSuperBits; end < kBits; end += kSuperBits) {
            const auto rank = rank_at(end);
            check_rank(rank);
            check_rank(rank + 1);
          }
          const auto tail_start = kBits - kBits % kSuperBits;
          const auto rank_before_tail = rank_at(tail_start);
          const auto count = rank_at(kBits);
          for (std::size_t rank = rank_before_tail + 1; rank <= count; ++rank) {
            check_rank(rank);
          }
        }
      }
    };
    check.template operator()<4096>();
    check.template operator()<64>();
    if (pattern == 0) {
      words.back() |= 1;
    } else {
      for (auto& word : words) {
        word = ~word;
      }
    }
  }
}

TEST(CompressedRankSelectTest, SkewedBlocksGapsAndTerminalSamples) {
  check_skewed_blocks_gaps_and_terminal_samples<false>();
}

TEST(CompressedRankSelectTest, HeavySkewedBlocksGapsAndTerminalSamples) {
  check_skewed_blocks_gaps_and_terminal_samples<true>();
}

}  // namespace
