#pragma once
#include <pixie/io/file_output_sink.h>
#include <pixie/serialization.h>

#include <cstdlib>

namespace pixie::io {
/// Stage in the destination directory so replacing even a mapped input is safe.
class StagedArtifact {
 public:
  template <class T>
  StagedArtifact(std::filesystem::path path, const T& value)
      : path_(std::move(path)) {
    if (path_.empty() || path_ == "-" || std::filesystem::is_directory(path_)) {
      throw std::invalid_argument("expected an output filename");
    }
    auto pattern = (path_.parent_path() / ".pixie-XXXXXX").string();
    if (!::mkdtemp(pattern.data())) {
      throw std::system_error(errno, std::generic_category(),
                              "cannot stage " + path_.string());
    }
    directory_ = pattern;
    try {
      FileOutputSink sink(directory_ / "data");
      BinaryWriter writer(sink);
      value.serialize(writer);
      writer.finish();
    } catch (...) {
      clean();
      throw;
    }
  }
  StagedArtifact(const StagedArtifact&) = delete;
  ~StagedArtifact() { clean(); }
  void commit() { std::filesystem::rename(directory_ / "data", path_); }
  void commit_pair(StagedArtifact& other) {
    bool existed = std::filesystem::symlink_status(path_).type() !=
                   std::filesystem::file_type::not_found;
    if (existed) {
      std::filesystem::create_hard_link(path_, directory_ / "old");
    }
    commit();
    try {
      other.commit();
    } catch (...) {
      if (existed) {
        std::filesystem::rename(directory_ / "old", path_);
      } else {
        std::filesystem::remove(path_);
      }
      throw;
    }
  }

 private:
  void clean() noexcept {
    std::error_code ec;
    std::filesystem::remove_all(directory_, ec);
  }
  std::filesystem::path path_, directory_;
};
}  // namespace pixie::io
