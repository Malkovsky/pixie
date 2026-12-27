#include <pixie/io/file_output_sink.h>
#include <pixie/io/mapped_file.h>
#include <pixie/lzend/index.h>

#include <charconv>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <span>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace {

using Index = pixie::LzEnd<std::uint8_t>;
using View = pixie::LzEndView<std::uint8_t>;

void usage() {
  std::cout << "Usage:\n"
               "  lzend_example build INPUT INDEX\n"
               "  lzend_example info INDEX\n"
               "  lzend_example byte INDEX POSITION\n"
               "  lzend_example extract INDEX LEFT RIGHT\n"
               "  lzend_example lines INDEX FIRST LAST\n"
               "Positions and half-open ranges are zero-based.\n";
}

std::size_t position(std::string_view text) {
  std::size_t result = 0;
  const auto [end, error] =
      std::from_chars(text.data(), text.data() + text.size(), result);
  if (error != std::errc{} || end != text.data() + text.size()) {
    throw std::invalid_argument("Expected a nonnegative position");
  }
  return result;
}

void build(const std::filesystem::path& input,
           const std::filesystem::path& output) {
  if (std::filesystem::exists(output) &&
      std::filesystem::equivalent(input, output)) {
    throw std::invalid_argument("Input and index must be different files");
  }
  const pixie::io::MappedFile source(input);
  const auto bytes = source.as_bytes();
  const std::span<const std::uint8_t> symbols(
      reinterpret_cast<const std::uint8_t*>(bytes.data()), bytes.size());
  const Index index(symbols, pixie::LzEndOptions{.protect_newlines = true});
  pixie::io::FileOutputSink sink(output);
  pixie::BinaryWriter writer(sink);
  index.serialize(writer);
  writer.finish();
  std::cerr << index.original_size() << " input bytes, " << index.size()
            << " phrases, " << index.line_count() << " lines, "
            << writer.size_bytes() << " artifact bytes\n";
}

void write(std::span<const std::uint8_t> bytes) {
  if (!bytes.empty()) {
    std::cout.write(reinterpret_cast<const char*>(bytes.data()), bytes.size());
  }
  if (!std::cout) {
    throw std::runtime_error("Failed to write extracted bytes");
  }
}

}  // namespace

int main(int argc, char** argv) {
  if (argc == 2 && std::string_view(argv[1]) == "--help") {
    usage();
    return 0;
  }
  if (argc < 3) {
    usage();
    return 2;
  }
  try {
    const std::string_view command(argv[1]);
    if (command == "build" && argc == 4) {
      build(argv[2], argv[3]);
      return 0;
    }
    if (!((command == "info" && argc == 3) ||
          (command == "byte" && argc == 4) ||
          ((command == "extract" || command == "lines") && argc == 5))) {
      usage();
      return 2;
    }
    const pixie::io::MappedFile file(argv[2]);
    pixie::BinaryReader reader(file.as_bytes());
    const auto index = View::deserialize(reader);
    if (!reader.empty()) {
      throw std::invalid_argument("Unexpected bytes after the LZ-End index");
    }
    if (command == "info") {
      std::cout << "bytes: " << index.original_size()
                << "\nphrases: " << index.size()
                << "\nartifact bytes: " << file.size_bytes()
                << "\nprotected newlines: " << index.protects_newlines()
                << '\n';
      if (index.protects_newlines()) {
        std::cout << "lines: " << index.line_count() << '\n';
      }
    } else if (command == "byte") {
      std::cout << static_cast<unsigned>(index.access(position(argv[3])))
                << '\n';
    } else {
      const auto left = position(argv[3]);
      const auto right = position(argv[4]);
      write(command == "lines" ? index.extract_lines(left, right)
                               : index.extract(left, right));
    }
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "lzend_example: " << error.what() << '\n';
    return 1;
  }
}
