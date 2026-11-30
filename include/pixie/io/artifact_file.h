#pragma once
#include <pixie/adapters/tree.h>
#include <pixie/artifact.h>
#include <pixie/io/mapped_file.h>
#include <pixie/permutations/static_permutation.h>

#include <fstream>

namespace pixie::io {
class ArtifactFile {
 public:
  ArtifactFile(const std::filesystem::path& path, std::string_view mode) {
    if (mode == "mmap") {
      map_ = std::make_shared<MappedFile>(path);
    } else if (mode == "ram") {
      std::ifstream file(path, std::ios::binary | std::ios::ate);
      auto length = file.tellg();
      if (length < 0) {
        throw std::invalid_argument("cannot read " + path.string());
      }
      const auto bytes = static_cast<std::uintmax_t>(length);
      if (bytes > data_.max_size() ||
          bytes > static_cast<std::uintmax_t>(
                      std::numeric_limits<std::streamsize>::max())) {
        throw std::length_error("artifact exceeds addressable memory");
      }
      data_.resize(static_cast<size_t>(bytes));
      file.seekg(0);
      if (!file.read(reinterpret_cast<char*>(data_.data()),
                     static_cast<std::streamsize>(bytes))) {
        throw std::invalid_argument("incomplete artifact read");
      }
    } else {
      throw std::invalid_argument("load_mode must be mmap or ram");
    }
  }
  BinaryReader reader() const {
    return BinaryReader(map_ ? map_->as_bytes()
                             : std::span<const std::byte>(data_));
  }
  adapters::RuntimeTree tree() const {
    auto r = reader();
    auto t = adapters::RuntimeTree::deserialize(r, map_);
    r.require_zero_padding(0);
    return t;
  }
  StaticPermutation permutation() const {
    auto r = reader();
    auto p =
        StaticPermutation::deserialize(r, DeserializationValidation::kFull);
    r.require_zero_padding(0);
    return p;
  }

 private:
  std::shared_ptr<MappedFile> map_;
  std::vector<std::byte> data_;
};

}  // namespace pixie::io
