#pragma once

#include <pixie/detail/serialization.h>

namespace pixie {
namespace detail {
consteval uint64_t artifact_tag(const char (&magic)[9]) {
  uint64_t tag = 0;
  for (unsigned i = 0; i < 8; ++i) {
    tag |= uint64_t(magic[i]) << (8 * i);
  }
  return tag;
}
}  // namespace detail

/// Eight printable bytes identify the artifact independently of its version.
enum class ArtifactKind : uint64_t {
  kPackedVector = detail::artifact_tag("PXINTVEC"),
  kMonotoneVector = detail::artifact_tag("PXMONVEC"),
  kPermutation = detail::artifact_tag("PXPERMUT"),
  kWaveletTree = detail::artifact_tag("PXWVTREE"),
  kCartesianRmq = detail::artifact_tag("PXCHBRMQ"),
  kRankSelect = detail::artifact_tag("PXRSBASE"),
  kCompressedRankSelect = detail::artifact_tag("PXRSCOMP"),
  kRmMBTree = detail::artifact_tag("PXRMMBTR"),
  kArchive = detail::artifact_tag("PXARCHIV"),
  kLzEnd = detail::artifact_tag("PXLZENDI"),
  kEliasFanoVector = detail::artifact_tag("PXELIASV"),
  kBPTree = detail::artifact_tag("PXBPTREE"),
  kLOUDSTree = detail::artifact_tag("PXLOTREE"),
  kDFUDSTree = detail::artifact_tag("PXDFTREE"),
  kForestCoverTree = detail::artifact_tag("PXFCTREE"),
};

struct ArtifactHeader {
  ArtifactKind kind;
  uint8_t version;
  size_t size_bytes;
};

/// Inspect a common header without consuming the caller's reader.
inline ArtifactHeader inspect_artifact(BinaryReader reader) {
  const auto available = reader.remaining();
  const auto kind = static_cast<ArtifactKind>(reader.read_u64());
  switch (kind) {
    case ArtifactKind::kPackedVector:
    case ArtifactKind::kMonotoneVector:
    case ArtifactKind::kPermutation:
    case ArtifactKind::kWaveletTree:
    case ArtifactKind::kCartesianRmq:
    case ArtifactKind::kRankSelect:
    case ArtifactKind::kCompressedRankSelect:
    case ArtifactKind::kRmMBTree:
    case ArtifactKind::kArchive:
    case ArtifactKind::kLzEnd:
    case ArtifactKind::kEliasFanoVector:
    case ArtifactKind::kBPTree:
    case ArtifactKind::kLOUDSTree:
    case ArtifactKind::kDFUDSTree:
    case ArtifactKind::kForestCoverTree:
      break;
    default:
      throw std::invalid_argument("Unknown artifact signature");
  }
  const auto version = reader.read_u8();
  for (unsigned i = 0; i < 7; ++i) {
    if (reader.read_u8()) {
      throw std::invalid_argument("Invalid artifact reserved byte");
    }
  }
  return {kind, version,
          detail::checked_artifact_size(reader.read_u64(), 24, available)};
}
}  // namespace pixie
