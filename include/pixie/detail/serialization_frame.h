#pragma once

#include <pixie/artifact.h>

namespace pixie::detail {

// Each independently readable section has a type tag, version and bounded
// payload. Lengths are relative to the section, so nesting needs no relocation.
inline size_t begin_frame(BinaryWriter& writer,
                          uint64_t tag,
                          uint8_t version = 1) {
  const auto begin = writer.size_bytes();
  writer.write_u64(tag);
  writer.write_u64(version);
  writer.write_u64_placeholder();
  return begin;
}

inline void end_frame(BinaryWriter& writer, size_t begin) {
  const auto padding = (8 - (writer.size_bytes() - begin) % 8) % 8;
  writer.write_zeros(padding);
  writer.patch_u64(begin + 16, writer.size_bytes() - begin);
}

inline BinaryReader read_frame(BinaryReader& reader, uint64_t tag) {
  const auto available = reader.remaining();
  if (reader.read_u64() != tag || reader.read_u64() != 1) {
    throw std::invalid_argument("Incompatible serialized section");
  }
  const auto bytes = checked_artifact_size(reader.read_u64(), 24, available);
  return reader.read_subreader(bytes - 24);
}

inline size_t begin_frame(BinaryWriter& writer,
                          ArtifactKind kind,
                          uint8_t version = 1) {
  return begin_frame(writer, static_cast<uint64_t>(kind), version);
}

inline bool has_signature(BinaryReader reader, ArtifactKind kind) {
  return reader.remaining() >= 8 &&
         reader.read_u64() == static_cast<uint64_t>(kind);
}

inline BinaryReader read_frame(BinaryReader& reader, ArtifactKind kind) {
  return read_frame(reader, static_cast<uint64_t>(kind));
}

inline BinaryReader read_frame(BinaryReader& reader,
                               ArtifactKind kind,
                               uint64_t legacy) {
  return has_signature(reader, kind) ? read_frame(reader, kind)
                                     : read_frame(reader, legacy);
}

// Earlier formats used two 32-bit fields between the signature and size.
inline BinaryReader read_legacy_frame(BinaryReader& reader,
                                      const std::array<uint8_t, 8>& magic,
                                      uint32_t version,
                                      uint32_t metadata) {
  const auto available = reader.remaining();
  require_magic(reader, magic);
  if (reader.read_u32() != version || reader.read_u32() != metadata) {
    throw std::invalid_argument("Incompatible legacy artifact header");
  }
  const auto size = checked_artifact_size(reader.read_u64(), 24, available);
  return reader.read_subreader(size - 24);
}
}  // namespace pixie::detail
