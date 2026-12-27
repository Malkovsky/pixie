#include <benchmark/benchmark.h>
#include <pixie/lzend/implementations.h>
#include <pixie/wavelet_tree/implementations.h>

#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "shifted_query_pool.h"

namespace {

using Symbol = std::uint8_t;
using Input = std::vector<Symbol>;
using LzEnd = pixie::LzEnd<Symbol>;
using Tree = pixie::WaveletTree<Symbol>;
enum class Layout {
  Parser,
  Wavelet,
  Plain,
  WaveletLzEnd,
  PlainEliasFano,
  EliasFano
};
enum class Operation { Build, Access, Extract, Read, Lines };
constexpr std::array<const char*, 6> kLayouts = {
    "parser",        "wavelet",        "lzend_plain",
    "lzend_wavelet", "lzend_plain_ef", "lzend_wavelet_ef"};

pixie::LzEndEncodingOptions encoding(Layout layout) {
  return {(layout == Layout::Plain || layout == Layout::PlainEliasFano)
              ? pixie::LzEndExtensionEncoding::kPlain
              : pixie::LzEndExtensionEncoding::kHuffmanWaveletTree,
          (layout == Layout::EliasFano || layout == Layout::PlainEliasFano)
              ? pixie::LzEndBoundaryEncoding::kEliasFano
              : pixie::LzEndBoundaryEncoding::kBitVector};
}

std::size_t environment_size(const char* name, std::size_t fallback) {
  const char* value = std::getenv(name);
  if (!value) {
    return fallback;
  }
  std::size_t result = 0;
  const std::string text(value);
  const auto parsed =
      std::from_chars(text.data(), text.data() + text.size(), result);
  if (parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size() ||
      result == 0 ||
      result >
          static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max())) {
    throw std::invalid_argument(std::string(name) +
                                " must be a positive integer fitting int64_t");
  }
  return result;
}

Input make_input(const std::string& dataset, std::size_t size) {
  if (dataset == "file") {
    std::ifstream stream(std::getenv("PIXIE_LZEND_INPUT"), std::ios::binary);
    if (!stream) {
      throw std::runtime_error("Cannot open PIXIE_LZEND_INPUT");
    }
    Input input{std::istreambuf_iterator<char>(stream), {}};
    if (stream.bad() || input.empty()) {
      throw std::runtime_error("Input file is empty or unreadable");
    }
    return input;
  }
  Input input(size);
  std::mt19937_64 random(42);
  constexpr std::string_view pattern =
      "the quick brown fox jumps over the lazy dog.\n";
  for (std::size_t i = 0; i < size; ++i) {
    if (dataset == "random") {
      input[i] = random() & 255;
    } else if (dataset == "alphabet4") {
      input[i] = random() & 3;
    } else if (dataset == "periodic") {
      input[i] = pattern[i % pattern.size()];
    } else {
      input[i] = 'a';
    }
  }
  return input;
}

template <Layout L>
auto build(const Input& input, const pixie::LzEndOptions& options) {
  if constexpr (L == Layout::Parser) {
    return pixie::SimpleLzEnd<Symbol>(input, options);
  } else if constexpr (L == Layout::Wavelet) {
    return Tree(256, input, pixie::WaveletTreeBuildType::Huffman);
  } else {
    return LzEnd(input, options, encoding(L));
  }
}

template <class Index>
std::size_t artifact_size(const Index& index) {
  // Explicit in-memory serialization, outside every measured interval.
  pixie::VectorOutputSink sink;
  pixie::BinaryWriter writer(sink);
  index.serialize(writer);
  writer.finish();
  return sink.bytes().size();
}

template <Layout L, class Index>
auto read(const Index& index, std::size_t left, std::size_t right) {
  if constexpr (L == Layout::Wavelet) {
    return index.get_segment(left, right);
  } else {
    return index.extract(left, right);
  }
}

template <Layout L, Operation Op>
void compare(benchmark::State& state,
             const std::string& dataset,
             std::size_t size,
             std::size_t max_phrase,
             std::size_t chunk,
             bool protect_newlines) {
  try {
    const Input input = make_input(dataset, size);
    const pixie::LzEndOptions options{.max_phrase_length = max_phrase,
                                      .protect_newlines = protect_newlines};
    if constexpr (Op == Operation::Read) {
      if (chunk > input.size()) {
        state.SkipWithError("read chunk exceeds input length");
        return;
      }
    }
    std::optional<decltype(build<L>(input, options))> index(
        build<L>(input, options));
    if constexpr (L != Layout::Parser) {
      const auto bytes = artifact_size(*index);
      state.counters["artifact_bytes"] = bytes;
      state.counters["compressed_per_input"] =
          static_cast<double>(bytes) / input.size();
    }
    state.counters["input_bytes"] = input.size();
    state.counters["retained_bytes"] = index->memory_usage_bytes();
    if constexpr (L != Layout::Wavelet) {
      state.counters["phrases"] = index->size();
    }
    // Reuse the shared shifting pool: identical deterministic queries across
    // layouts without replaying the same positions on every pool wrap.
    pixie::benchmarks::ShiftedQueryPool positions(0, input.size() - 1, 239);
    const auto extract_length = std::min<std::size_t>(128, input.size());
    pixie::benchmarks::ShiftedQueryPool starts(0, input.size() - extract_length,
                                               239);
    // Validate representative reads before starting timing.
    for (std::size_t i = 0; i < 64; ++i) {
      const auto position = positions.next();
      const auto start = starts.next();
      const auto probe = read<L>(*index, start, start + extract_length);
      if (index->access(position) != input[position] ||
          !std::equal(probe.begin(), probe.end(), input.begin() + start)) {
        state.SkipWithError("query validation failed");
        return;
      }
    }
    positions.reset();
    starts.reset();
    std::vector<std::size_t> line_ends;
    if constexpr (Op == Operation::Lines) {
      for (std::size_t i = 0; i < input.size(); ++i) {
        if (input[i] == '\n') {
          line_ends.push_back(i + 1);
        }
      }
      if (line_ends.empty() || line_ends.back() != input.size()) {
        line_ends.push_back(input.size());
      }
    }
    const auto lines = std::min<std::size_t>(10, line_ends.size());
    pixie::benchmarks::ShiftedQueryPool line_starts(0, line_ends.size() - lines,
                                                    239);
    const auto read_lines = [&](std::size_t first) {
      if constexpr (L == Layout::Wavelet) {
        const auto boundary = [&](std::size_t line) {
          return line == 0                  ? 0
                 : line == line_ends.size() ? input.size()
                                            : index->select('\n', line) + 1;
        };
        return index->get_segment(boundary(first), boundary(first + lines));
      } else {
        return index->extract_lines(first, first + lines);
      }
    };
    if constexpr (Op == Operation::Lines) {
      const auto probe = read_lines(0);
      if (probe.size() != line_ends[lines - 1] ||
          !std::equal(probe.begin(), probe.end(), input.begin())) {
        state.SkipWithError("line validation failed");
        return;
      }
    }
    if constexpr (Op == Operation::Build) {
      index.reset();
    }
    std::size_t cursor = 0;
    std::int64_t bytes_read = 0;
    for (auto _ : state) {
      if constexpr (Op == Operation::Build) {
        const auto start = std::chrono::steady_clock::now();
        auto built = build<L>(input, options);
        benchmark::DoNotOptimize(built);
        const auto finish = std::chrono::steady_clock::now();
        state.SetIterationTime(
            std::chrono::duration<double>(finish - start).count());
      } else if constexpr (Op == Operation::Access) {
        const auto position = positions.next();
        benchmark::DoNotOptimize(index->access(position));
      } else if constexpr (Op == Operation::Extract) {
        const auto start = starts.next();
        const auto output = read<L>(*index, start, start + extract_length);
        benchmark::DoNotOptimize(output.data());
        benchmark::ClobberMemory();
        bytes_read += static_cast<std::int64_t>(extract_length);
      } else if constexpr (Op == Operation::Lines) {
        const auto output = read_lines(line_starts.next());
        benchmark::DoNotOptimize(output.data());
        benchmark::ClobberMemory();
        bytes_read += static_cast<std::int64_t>(output.size());
      } else {
        const auto count = std::min(chunk, input.size() - cursor);
        const auto output = read<L>(*index, cursor, cursor + count);
        benchmark::DoNotOptimize(output.data());
        benchmark::ClobberMemory();
        bytes_read += static_cast<std::int64_t>(count);
        cursor += count;
        if (cursor == input.size()) {
          cursor = 0;
        }
      }
    }
    if constexpr (Op == Operation::Build) {
      state.SetBytesProcessed(state.iterations() *
                              static_cast<std::int64_t>(input.size()));
    } else if constexpr (Op == Operation::Access) {
      state.SetItemsProcessed(state.iterations());
    } else {
      state.SetBytesProcessed(bytes_read);
    }
  } catch (const std::exception& error) {
    state.SkipWithError(error.what());
  }
}

template <Layout L>
void register_layout(const std::string& dataset,
                     std::size_t size,
                     std::size_t max_phrase,
                     std::size_t chunk,
                     bool protect_newlines) {
  const std::string prefix = std::string("compression/") +
                             kLayouts[static_cast<int>(L)] + "/" + dataset;
  const std::string suffix = "/N:" + std::to_string(size) +
                             "/max_phrase:" + std::to_string(max_phrase) +
                             "/protect_lf:" + std::to_string(protect_newlines);
  benchmark::RegisterBenchmark((prefix + "/build" + suffix).c_str(),
                               &compare<L, Operation::Build>, dataset, size,
                               max_phrase, chunk, protect_newlines)
      ->UseManualTime()
      ->Unit(benchmark::kMillisecond);
  benchmark::RegisterBenchmark((prefix + "/access" + suffix).c_str(),
                               &compare<L, Operation::Access>, dataset, size,
                               max_phrase, chunk, protect_newlines)
      ->UseRealTime()
      ->Unit(benchmark::kNanosecond);
  benchmark::RegisterBenchmark(
      (prefix + "/extract" + suffix +
       "/length:" + std::to_string(std::min<std::size_t>(128, size)))
          .c_str(),
      &compare<L, Operation::Extract>, dataset, size, max_phrase, chunk,
      protect_newlines)
      ->UseRealTime()
      ->Unit(benchmark::kMicrosecond);
  benchmark::RegisterBenchmark(
      (prefix + "/read" + suffix + "/chunk:" + std::to_string(chunk)).c_str(),
      &compare<L, Operation::Read>, dataset, size, max_phrase, chunk,
      protect_newlines)
      ->UseRealTime()
      ->Unit(benchmark::kMicrosecond);
  if (protect_newlines) {
    benchmark::RegisterBenchmark(
        (prefix + "/lines" + suffix + "/count:10").c_str(),
        &compare<L, Operation::Lines>, dataset, size, max_phrase, chunk,
        protect_newlines)
        ->UseRealTime()
        ->Unit(benchmark::kMicrosecond);
  }
}

void register_comparisons() {
  auto size = environment_size("PIXIE_LZEND_SIZE", 1 << 18);
  if (const auto* path = std::getenv("PIXIE_LZEND_INPUT")) {
    size = std::filesystem::file_size(path);
    if (size == 0) {
      throw std::invalid_argument("Input file is empty");
    }
  }
  const auto max_phrase = environment_size(
      "PIXIE_LZEND_MAX_PHRASE", std::numeric_limits<std::size_t>::max());
  const auto chunk = environment_size("PIXIE_LZEND_CHUNK", 1 << 16);
  const bool protect_newlines =
      environment_size("PIXIE_LZEND_PROTECT_NEWLINES", 0) != 0;
  std::vector<std::string> datasets = {"random", "alphabet4", "periodic",
                                       "repeated"};
  if (std::getenv("PIXIE_LZEND_INPUT")) {
    datasets = {"file"};
  }
  for (const auto& dataset : datasets) {
    register_layout<Layout::Parser>(dataset, size, max_phrase, chunk,
                                    protect_newlines);
    register_layout<Layout::Wavelet>(dataset, size, max_phrase, chunk,
                                     protect_newlines);
    register_layout<Layout::Plain>(dataset, size, max_phrase, chunk,
                                   protect_newlines);
    register_layout<Layout::WaveletLzEnd>(dataset, size, max_phrase, chunk,
                                          protect_newlines);
    register_layout<Layout::PlainEliasFano>(dataset, size, max_phrase, chunk,
                                            protect_newlines);
    register_layout<Layout::EliasFano>(dataset, size, max_phrase, chunk,
                                       protect_newlines);
  }
}

}  // namespace

int main(int argc, char** argv) {
  benchmark::Initialize(&argc, argv);
  if (benchmark::ReportUnrecognizedArguments(argc, argv)) {
    return 1;
  }
  try {
    register_comparisons();
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
  benchmark::RunSpecifiedBenchmarks();
  benchmark::Shutdown();
}
