#pragma once

#include <bit>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include "pixie/decision_tree/detail/optimized_io.h"
#include "pixie/decision_tree/forest.h"
#include "pixie/decision_tree/oblivious.h"

namespace pixie::decision_tree {

/// Source annotations. Extra is opaque to the evaluator and both archive
/// codecs.
struct ModelMetadata {
  std::string source, objective;
  std::vector<std::string> feature_names;
  std::string extra;
};

/// Portable archive layouts. Symmetric trees share a single level layout.
enum class ArchiveFormat : uint8_t { Logical, Throughput, Balanced };

/// Owning dispatch boundary for source importers, Python and CLI.
class Model {
  using Engine = std::variant<DecisionForest<float>,
                              DecisionForest<double>,
                              ObliviousForest<float>,
                              ObliviousForest<double>>;
  Engine engine_;
  ModelMetadata metadata_;
  size_t width_;
  static constexpr auto tag = pixie::detail::artifact_tag("PXDTMODL");

 public:
  /// Takes ownership. An explicit training width may include unused columns.
  explicit Model(Engine engine,
                 ModelMetadata metadata = {},
                 size_t feature_count = 0)
      : engine_(std::move(engine)),
        metadata_(std::move(metadata)),
        width_(feature_count) {
    auto minimum =
        std::visit([](const auto& f) { return f.feature_count(); }, engine_);
    if (!width_) {
      width_ = minimum;
    }
    if (width_ < minimum || (!metadata_.feature_names.empty() &&
                             metadata_.feature_names.size() != width_)) {
      throw std::invalid_argument("Invalid model feature dimensions");
    }
  }
  /// Borrowed for the lifetime of this model.
  const ModelMetadata& metadata() const { return metadata_; }
  /// Input matrix must have this many columns in training order.
  size_t feature_count() const { return width_; }
  /// True for models expecting float rather than double input.
  bool is_float32() const {
    return std::holds_alternative<DecisionForest<float>>(engine_) ||
           std::holds_alternative<ObliviousForest<float>>(engine_);
  }
  /// True for shared-level topology.
  bool is_oblivious() const {
    return std::holds_alternative<ObliviousForest<float>>(engine_) ||
           std::holds_alternative<ObliviousForest<double>>(engine_);
  }
  /// Number of physical trees.
  size_t tree_count() const {
    return std::visit([](const auto& f) { return f.tree_count(); }, engine_);
  }
  /// Number of aggregate scores per row.
  size_t output_count() const {
    return std::visit([](const auto& f) { return f.output_count(); }, engine_);
  }
  /// True if stored leaf values already include weights.
  bool fuse_weights() const {
    return std::visit([](const auto& f) { return f.fuse_weights(); }, engine_);
  }
  /// Per-tree output column boundaries, borrowed from the model.
  std::span<const size_t> tree_output_offsets() const {
    return std::visit([](const auto& f) { return f.tree_output_offsets(); },
                      engine_);
  }
  /// First aggregate channel for each physical tree, borrowed from the model.
  std::span<const size_t> tree_outputs() const {
    return std::visit([](const auto& f) { return f.tree_outputs(); }, engine_);
  }
  /// Borrowed unfused multipliers, or ones when fused.
  std::span<const double> weights() const {
    return std::visit([](const auto& f) { return f.weights(); }, engine_);
  }
  /// Borrowed score offsets.
  std::span<const double> bias() const {
    return std::visit([](const auto& f) { return f.bias(); }, engine_);
  }
  /// Multiplier applied before adding bias.
  double scale() const {
    return std::visit([](const auto& f) { return f.scale(); }, engine_);
  }

  /// Write raw scores for trees [0,limit), default all. Wrong precision, shape
  /// or prefix throws invalid_argument. No input or output is retained.
  template <class T>
  void predict(std::span<const T> x,
               size_t rows,
               size_t width,
               std::span<double> out,
               Accumulation mode = Accumulation::Fast,
               size_t limit = SIZE_MAX) const {
    dispatch<T>(width, [&](const auto& f) {
      f.predict(x, rows, width, out, mode, limit);
    });
  }
  /// As predict, but concatenate leaf outputs without bias, scale or padding.
  template <class T>
  void predict_per_tree(std::span<const T> x,
                        size_t rows,
                        size_t width,
                        std::span<double> out,
                        size_t limit = SIZE_MAX) const {
    dispatch<T>(width, [&](const auto& f) {
      f.predict_per_tree(x, rows, width, out, limit);
    });
  }

  /// Write one framed model. Metadata can be omitted without changing scores.
  void serialize(BinaryWriter& w,
                 ArchiveFormat format = ArchiveFormat::Logical,
                 bool include_metadata = true) const {
    if (format > ArchiveFormat::Balanced) {
      throw std::invalid_argument("Invalid archive format");
    }
    auto start = pixie::detail::begin_frame(w, tag);
    w.write_u8(static_cast<uint8_t>(format));
    w.write_u8(is_float32() ? 4 : 8);
    w.write_u8(is_oblivious());
    w.write_u8(fuse_weights());
    w.write_size(width_);
    w.write_u8(include_metadata);
    if (include_metadata) {
      auto text = [&](const std::string& str) {
        w.write_size(str.size());
        w.write_bytes(std::as_bytes(std::span(str)));
      };
      text(metadata_.source);
      text(metadata_.objective);
      text(metadata_.extra);
      w.write_size(metadata_.feature_names.size());
      for (auto& key : metadata_.feature_names) {
        text(key);
      }
    }
    std::visit([&](const auto& f) { write_engine(w, f, format); }, engine_);
    pixie::detail::end_frame(w, start);
  }

  /// Read one owned model, advancing only on success. Legacy PXFOREST frames
  /// are fused. No load policy can recover weights from fused leaf payloads.
  static Model deserialize(BinaryReader& reader,
                           Optimization policy = Optimization::Balanced,
                           std::optional<bool> fuse_weights = {}) {
    if (policy > Optimization::Scalar) {
      throw std::invalid_argument("Invalid optimization");
    }
    auto next = reader;
    auto probe = next;
    auto signature = probe.read_u64();
    bool legacy =
        signature == detail::kForestTag || signature == detail::kUnfusedTag;
    auto body = pixie::detail::read_frame(next, legacy ? signature : tag);
    auto format = legacy ? ArchiveFormat::Logical
                         : static_cast<ArchiveFormat>(body.read_u8());
    auto precision = body.read_u8();
    auto flag = [&]() {
      auto v = body.read_u8();
      if (v > 1) {
        throw SerializationError("Invalid forest flag", body.byte_offset() - 1);
      }
      return v != 0;
    };
    bool symmetric = !legacy && flag();
    bool fused = legacy ? signature == detail::kForestTag : flag();
    if (format > ArchiveFormat::Balanced ||
        (precision != 4 && precision != 8)) {
      throw SerializationError("Invalid model format", reader.byte_offset());
    }
    if (fused && !fuse_weights.value_or(true)) {
      throw std::invalid_argument("Cannot recover unfused tree values");
    }
    bool load_fused = fuse_weights.value_or(fused);
    size_t width = legacy ? 0 : body.read_size();
    ModelMetadata metadata;
    if (!legacy && flag()) {
      auto text = [&]() {
        auto bytes = body.read_bytes(body.read_size());
        return std::string(reinterpret_cast<const char*>(bytes.data()),
                           bytes.size());
      };
      metadata.source = text();
      metadata.objective = text();
      metadata.extra = text();
      auto count = body.read_size();
      if ((count && count != width) || count > body.remaining() / 8) {
        throw SerializationError("Invalid feature names", body.byte_offset());
      }
      for (size_t i = 0; i < count; ++i) {
        metadata.feature_names.push_back(text());
      }
    }
    auto read = [&]<class T>() -> Engine {
      if (symmetric) {
        return read_symmetric<T>(body, fused, load_fused);
      }
      if (format != ArchiveFormat::Logical) {
        return detail::ReadOptimized<T>(
            body, policy, format == ArchiveFormat::Balanced, fused, load_fused);
      }
      auto input = legacy ? reader : body;
      auto peek = input;
      if (peek.read_u64() !=
          (fused ? detail::kForestTag : detail::kUnfusedTag)) {
        throw SerializationError("Inconsistent weight state",
                                 input.byte_offset());
      }
      auto f =
          detail::ReadForest<T, DecisionForest<T>>(input, policy, load_fused);
      if (!legacy) {
        body = input;
      }
      return f;
    };
    Model result(precision == 4 ? read.template operator()<float>()
                                : read.template operator()<double>(),
                 std::move(metadata), width);
    if (!legacy) {
      body.require_zero_padding(7);
      if (width != result.feature_count()) {
        throw SerializationError("Inconsistent feature count",
                                 reader.byte_offset());
      }
    }
    reader = next;
    return result;
  }

 private:
  template <class T, class Fn>
  void dispatch(size_t width, Fn fn) const {
    if (width != width_) {
      throw std::invalid_argument("Wrong input width");
    }
    if (auto* f = std::get_if<DecisionForest<T>>(&engine_)) {
      fn(*f);
    } else if (auto* o = std::get_if<ObliviousForest<T>>(&engine_)) {
      fn(*o);
    } else {
      throw std::invalid_argument("Wrong feature precision");
    }
  }
  template <class T>
  static void write_engine(BinaryWriter& w,
                           const DecisionForest<T>& f,
                           ArchiveFormat format) {
    f.with_descriptor([&](ForestDescriptor<T> d) {
      if (format == ArchiveFormat::Logical) {
        detail::WriteForest(w, d);
      } else {
        detail::WriteOptimized(w, d, format == ArchiveFormat::Balanced);
      }
    });
  }
  template <class T>
  static void write_engine(BinaryWriter& w,
                           const ObliviousForest<T>& f,
                           ArchiveFormat) {
    w.write_size(f.output_count());
    w.write_u64(std::bit_cast<uint64_t>(f.scale()));
    for (double v : f.bias()) {
      w.write_u64(std::bit_cast<uint64_t>(v));
    }
    w.write_size(f.tree_count());
    f.with_trees([&](std::span<const ObliviousTree<T>> trees) {
      for (auto& t : trees) {
        w.write_size(t.levels.size());
        w.write_u64(std::bit_cast<uint64_t>(t.weight));
        for (auto& level : t.levels) {
          w.write_u32(level.feature);
          if constexpr (sizeof(T) == 4) {
            w.write_u32(std::bit_cast<uint32_t>(level.threshold));
          } else {
            w.write_u64(std::bit_cast<uint64_t>(level.threshold));
          }
          w.write_u8(static_cast<uint8_t>(level.comparison));
          w.write_u8(static_cast<uint8_t>(level.missing));
        }
        for (double value : t.leaves) {
          w.write_u64(std::bit_cast<uint64_t>(value));
        }
      }
    });
  }
  template <class T>
  static ObliviousForest<T> read_symmetric(BinaryReader& r,
                                           bool fused,
                                           bool load_fused) {
    auto number = [&] { return std::bit_cast<double>(r.read_u64()); };
    auto dims = r.read_size();
    double scale = number();
    if (!dims || dims > r.remaining() / 8) {
      throw SerializationError("Invalid symmetric width", r.byte_offset());
    }
    std::vector<double> bias(dims);
    for (auto& v : bias) {
      v = number();
    }
    auto n = r.read_size();
    if (n > r.remaining() / 24) {
      throw SerializationError("Invalid tree count", r.byte_offset());
    }
    std::vector<ObliviousTree<T>> trees(n);
    std::vector<std::vector<ObliviousLevel<T>>> levels(n);
    std::vector<std::vector<double>> values(n);
    for (size_t i = 0; i < n; i++) {
      auto depth = r.read_size();
      auto weight = number();
      if (depth >= 64 || (fused && weight != 1)) {
        throw SerializationError("Invalid symmetric tree", r.byte_offset());
      }
      levels[i].resize(depth);
      for (auto& level : levels[i]) {
        level.feature = r.read_u32();
        if constexpr (sizeof(T) == 4) {
          level.threshold = std::bit_cast<float>(r.read_u32());
        } else {
          level.threshold = number();
        }
        level.comparison = static_cast<Comparison>(r.read_u8());
        level.missing = static_cast<MissingDirection>(r.read_u8());
      }
      if (dims > ((r.remaining() / 8) >> depth)) {
        throw SerializationError("Invalid leaf count", r.byte_offset());
      }
      values[i].resize(dims << depth);
      for (auto& v : values[i]) {
        v = number();
      }
      trees[i] = {levels[i], values[i], weight};
    }
    return ObliviousForest<T>(trees, bias, scale, load_fused);
  }
};
}  // namespace pixie::decision_tree
