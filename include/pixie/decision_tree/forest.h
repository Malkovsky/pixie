#pragma once

#include <array>
#include <map>
#include <optional>
#include <string>
#include <type_traits>

#include "pixie/decision_tree/detail/compact_forest.h"
#include "pixie/decision_tree/detail/compensation.h"
#include "pixie/decision_tree/detail/forest_io.h"
#include "pixie/decision_tree/detail/packed_bottom.h"
#include "pixie/decision_tree/detail/path_mask.h"

namespace pixie::decision_tree {

/// Immutable compiled forest. Serialization reconstructs predicates
/// and leaf values on demand. Internal node and leaf numbering may change.
template <class FloatType>
class DecisionForest final
    : public DecisionForestBase<DecisionForest<FloatType>, FloatType>,
      public SerializationBase<DecisionForest<FloatType>> {
  static_assert(std::is_same_v<FloatType, float> ||
                std::is_same_v<FloatType, double>);
  friend class DecisionForestBase<DecisionForest, FloatType>;
  friend class SerializationBase<DecisionForest>;
  std::optional<detail::PackedBottomForest<FloatType>> packed_;
  std::optional<detail::PathMaskForest<FloatType>> path_;
  std::optional<detail::CompactForest<FloatType>> compact_;
  // Only multi-output models need the inverse mapping to source tree order.
  std::vector<DecisionForest> channels_;
  std::vector<std::vector<std::size_t>> indices_;
  std::vector<std::size_t> offsets_, outputs_;
  std::vector<double> bias_, weights_;
  bool fused_, weighted_ = false;
  std::size_t width_, count_, leaves_ = 0;
  double scale_, magnitude_ = 0;

 public:
  /// Borrows descriptors through construction. Finite category inputs in
  /// (-1,2^32) truncate toward zero; NaNs follow the split's missing direction.
  /// Throws invalid_argument for malformed topology, predicates or dimensions.
  /// Balanced and Throughput require scalar leaves and at most 128 distinct
  /// (feature, predicate kind) pairs per output. Packed capacity failures
  /// (including 24-bit table limits) throw length_error on construction or
  /// loading. Choose Optimization::Scalar explicitly for unsupported models.
  /// Bias is copied. Pass Optimization to deserialize(reader, optimization) to
  /// choose the index policy independently of the serialized model.
  explicit DecisionForest(ForestDescriptor<FloatType> model,
                          Optimization optimization = Optimization::Balanced)
      : fused_(model.fuse_weights),
        width_(model.feature_count),
        count_(model.trees.size()),
        scale_(model.scale) {
    const auto trees = model.trees;
    if (optimization > Optimization::Scalar || !model.output_count ||
        (!model.bias.empty() && model.bias.size() != model.output_count)) {
      throw std::invalid_argument("Invalid bias or output count");
    }
    bias_.resize(model.output_count);
    std::copy(model.bias.begin(), model.bias.end(), bias_.begin());
    std::size_t largest = 0;
    offsets_.reserve(count_ + 1);
    outputs_.reserve(count_);
    weights_.reserve(count_);
    offsets_.push_back(0);
    for (const auto& tree : trees) {
      const auto count = tree.output_count;
      if (!count || tree.output >= bias_.size() ||
          count > bias_.size() - tree.output || tree.leaves.size() % count ||
          tree.leaves.size() / count != tree.splits.size() + 1) {
        throw std::invalid_argument("Invalid tree output range or leaf count");
      }
      if (count > SIZE_MAX - offsets_.back() ||
          tree.splits.size() >= SIZE_MAX - leaves_) {
        throw std::invalid_argument("Forest dimensions overflow");
      }
      offsets_.push_back(offsets_.back() + count);
      outputs_.push_back(tree.output);
      weights_.push_back(fused_ ? 1. : tree.weight);
      weighted_ |= weights_.back() != 1.;
      largest = std::max(largest, tree.splits.size());
      leaves_ += tree.splits.size() + 1;
      for (const auto& s : tree.splits) {
        if (s.comparison > Comparison::In ||
            s.missing > MissingDirection::Right || s.feature == UINT32_MAX ||
            (s.comparison != Comparison::In && !s.categories.empty())) {
          throw std::invalid_argument("Invalid split");
        }
        width_ = std::max(width_, std::size_t(s.feature) + 1);
      }
    }
    if (model.feature_count && width_ > model.feature_count) {
      throw std::invalid_argument("Insufficient feature count");
    }
    if (optimization == Optimization::Scalar) {
      compact_.emplace(trees, fused_);
    } else if (model.output_count == 1) {
      compile(trees, optimization == Optimization::Balanced ? largest : 0);
    } else {
      compile_channels(trees, optimization);
    }
  }

 private:
  void compile_channels(std::span<const Tree<FloatType>> trees,
                        Optimization optimization) {
    std::map<std::uint32_t, std::vector<std::size_t>> groups;
    for (std::size_t i = 0; i < trees.size(); ++i) {
      if (trees[i].output_count != 1) {
        throw std::length_error("Vector leaves require Optimization::Scalar");
      }
      groups[trees[i].output].push_back(i);
    }
    channels_.reserve(groups.size());
    for (auto& [output, indices] : groups) {
      std::vector<Tree<FloatType>> local;
      local.reserve(indices.size());
      for (auto i : indices) {
        local.push_back(trees[i]);
        local.back().output = 0;
      }
      channels_.emplace_back(
          ForestDescriptor<FloatType>{.trees = local, .fuse_weights = fused_},
          optimization);
      indices_.push_back(std::move(indices));
    }
  }

  void compile(std::span<const Tree<FloatType>> trees,
               std::size_t indexed_splits) {
    std::vector<std::vector<detail::MixedSplit<FloatType>>> nodes(count_);
    std::vector<std::vector<double>> values(count_);
    for (std::size_t i = 0; i < count_; ++i) {
      const auto& tree = trees[i];
      nodes[i].reserve(tree.splits.size());
      for (const auto& s : tree.splits) {
        const bool right = s.missing == MissingDirection::Right;
        const bool category = s.comparison == Comparison::In;
        // Strict -infinity is false for every nonmissing input.
        const auto threshold = category
                                   ? -std::numeric_limits<FloatType>::infinity()
                                   : s.threshold;
        nodes[i].push_back(
            {{s.feature, threshold, s.left, s.right,
              s.comparison != Comparison::LessEqual, right, category && !right},
             {s.categories.begin(), s.categories.end()}});
      }
      double bound = 0;
      values[i].reserve(tree.leaves.size());
      for (double x : tree.leaves) {
        const auto value = fused_ ? x * tree.weight : x;
        values[i].push_back(value);
        bound = std::max(bound, std::abs(value));
      }
      magnitude_ += bound;
    }
    try {
      packed_.emplace(nodes, values);
    } catch (const std::length_error& e) {
      throw std::length_error(std::string(e.what()) +
                              "; use Optimization::Scalar");
    }
    if (indexed_splits >= 32) {
      packed_->index_short_batches();
    } else if (indexed_splits) {
      try {
        // Bound the optional dense bin-by-tree index for wide domains.
        path_.emplace(nodes, values, 16u << 20);
      } catch (const std::length_error&) {
        // Packed also handles short batches.
      }
    }
  }

  std::size_t tree_count_impl() const noexcept { return count_; }
  std::span<const std::size_t> tree_output_offsets_impl() const noexcept {
    return offsets_;
  }
  std::span<const std::size_t> tree_outputs_impl() const noexcept {
    return outputs_;
  }
  std::span<const double> weights_impl() const noexcept { return weights_; }
  std::span<const double> bias_impl() const noexcept { return bias_; }
  double scale_impl() const noexcept { return scale_; }
  bool fuse_weights_impl() const noexcept { return fused_; }
  std::size_t feature_count_impl() const noexcept { return width_; }
  std::size_t output_count_impl() const noexcept { return bias_.size(); }
  std::size_t leaf_count_impl() const noexcept { return leaves_; }
  std::size_t size_bytes_impl() const noexcept {
    auto bytes = bias_.capacity() * sizeof(double) +
                 (packed_ ? packed_->size_bytes() : 0) +
                 (compact_ ? compact_->size_bytes() : 0) +
                 (path_ ? path_->size_bytes() : 0) +
                 channels_.capacity() * sizeof(DecisionForest) +
                 outputs_.capacity() * sizeof(std::size_t) +
                 offsets_.capacity() * sizeof(std::size_t) +
                 weights_.capacity() * sizeof(double) +
                 indices_.capacity() * sizeof(std::vector<std::size_t>);
    for (std::size_t c = 0; c < channels_.size(); ++c) {
      bytes += channels_[c].size_bytes() +
               indices_[c].capacity() * sizeof(std::size_t);
    }
    return bytes;
  }

  std::size_t channel_limit(std::size_t c, std::size_t k) const {
    const auto& indices = indices_[c];
    return k == count_ ? indices.size()
                       : std::lower_bound(indices.begin(), indices.end(), k) -
                             indices.begin();
  }

  void predict_per_tree_impl(std::span<const FloatType> input,
                             std::size_t rows,
                             std::size_t columns,
                             std::span<double> out,
                             std::size_t k) const {
    if (compact_) {
      const auto stride = offsets_[k];
      for (std::size_t r = 0; r < rows; ++r) {
        compact_->contributions(input.subspan(r * columns, columns), k,
                                out.subspan(r * stride, stride));
      }
      return;
    }
    if (bias_.size() > 1) {
      for (std::size_t c = 0; c < channels_.size(); ++c) {
        const auto& indices = indices_[c];
        const auto limit = channel_limit(c, k);
        if (!limit) {
          continue;
        }
        std::vector<double> parts(limit);
        for (std::size_t r = 0; r < rows; ++r) {
          channels_[c].predict_per_tree_impl(
              input.subspan(r * columns, columns), 1, columns, parts, limit);
          for (std::size_t j = 0; j < limit; ++j) {
            out[r * k + indices[j]] = parts[j];
          }
        }
      }
      return;
    }
    if (path_ && k == count_) {
      auto dest = out.begin();
      for (std::size_t i = 0; i < rows; ++i) {
        path_->visit(input.subspan(i * columns, columns),
                     [&](double value) { *dest++ = value; });
      }
      return;
    }
    for (std::size_t i = 0; i < rows; ++i) {
      packed_->contributions(input.subspan(i * columns, columns),
                             out.subspan(i * k, k));
    }
  }
  void fast(std::span<const FloatType> input,
            std::size_t rows,
            std::size_t columns,
            std::span<double> out) const {
#if defined(__AVX512BW__)
    constexpr std::size_t batch = 64;
#elif defined(__aarch64__) && defined(__ARM_NEON)
    const std::size_t batch = packed_->hierarchical() || width_ < 8
                                  ? SIZE_MAX
                                  : (width_ <= 12 ? 64 : 16);
#elif defined(__AVX2__)
    // AVX2 digit comparisons and category probes cost more than combining
    // precomputed path masks, even when all sample lanes are occupied.
    const std::size_t batch = packed_->hierarchical() ? SIZE_MAX : 256;
#else
    constexpr std::size_t batch = SIZE_MAX;
#endif
    if (path_ && rows < batch) {
      for (auto& sum : out) {
        sum = path_->evaluate(input.first(columns));
        input = input.subspan(columns);
      }
      return;
    }
    packed_->evaluate(input, rows, columns, out);
  }
  void predict_impl(std::span<const FloatType> input,
                    std::size_t rows,
                    std::size_t columns,
                    std::span<double> out,
                    Accumulation accumulation,
                    std::size_t k) const {
    const bool accurate = accumulation == Accumulation::Accurate;
    if (compact_) {
      compact_->evaluate(input, rows, columns, out, bias_.size(),
                         std::span(weights_).first(k), accurate);
    } else if (bias_.size() > 1) {
      std::fill(out.begin(), out.end(), 0.0);
      std::array<double, 256> buffer;
      for (std::size_t r = 0; r < rows; r += buffer.size()) {
        auto n = std::min(buffer.size(), rows - r);
        for (std::size_t c = 0; c < channels_.size(); ++c) {
          const auto limit = channel_limit(c, k);
          if (!limit) {
            continue;
          }
          channels_[c].predict_impl(input.subspan(r * columns, n * columns), n,
                                    columns, std::span(buffer).first(n),
                                    accumulation, limit);
          const auto output = outputs_[indices_[c].front()];
          for (std::size_t i = 0; i < n; ++i) {
            out[(r + i) * bias_.size() + output] = buffer[i];
          }
        }
      }
    } else if (weighted_) {
      std::vector<double> parts(k);
      for (auto& score : out) {
        predict_per_tree_impl(input.first(columns), 1, columns, parts, k);
        double sum = 0, correction = 0;
        for (std::size_t i = 0; i < k; ++i) {
          const double x = parts[i] * weights_[i];
          if (accurate) {
            detail::AddCompensated(sum, correction, x);
          } else {
            sum += x;
          }
        }
        score = sum + correction;
        input = input.subspan(columns);
      }
    } else if (accurate && path_ && k == count_ &&
               (rows < 16 || count_ <= 64)) {
      for (auto& score : out) {
        double sum = 0, correction = 0;
        path_->visit(input.first(columns), [&](double value) {
          detail::AddCompensated(sum, correction, value);
        });
        score = sum + correction;
        input = input.subspan(columns);
      }
    } else if (accurate) {
      detail::Compensated(*packed_, input, rows, columns, out, k, magnitude_);
    } else if (k != count_) {
      packed_->evaluate_range(input, rows, columns, out, 0, k);
    } else {
      fast(input, rows, columns, out);
    }
    if (bias_.size() == 1) {
      if (scale_ != 1 || bias_[0] != 0) {
        for (auto& x : out) {
          x = bias_[0] + scale_ * x;
        }
      }
    } else {
      for (std::size_t i = 0; i < out.size(); ++i) {
        out[i] = bias_[i % bias_.size()] + scale_ * out[i];
      }
    }
  }

 public:
  /// Invoke callback once with a source-order descriptor of the stored model.
  /// Fused trees have unit weights. All borrowed spans expire on return.
  template <class Callback>
  void with_descriptor(Callback&& callback) const {
    auto write = [&](std::span<const Tree<FloatType>> trees) {
      callback(ForestDescriptor<FloatType>{trees, width_, bias_.size(), bias_,
                                           scale_, fused_});
    };
    if (compact_) {
      return compact_->with_views(weights_, write);
    }
    using Export = decltype(packed_->export_model());
    Export model;
    auto& [trees, values] = model;
    if (packed_) {
      model = packed_->export_model();
    } else {
      trees.resize(count_);
      values.resize(count_);
      for (std::size_t c = 0; c < channels_.size(); ++c) {
        auto [nodes, leaves] = channels_[c].packed_->export_model();
        for (std::size_t j = 0; j < nodes.size(); ++j) {
          trees[indices_[c][j]] = std::move(nodes[j]);
          values[indices_[c][j]] = std::move(leaves[j]);
        }
      }
    }
    std::vector<std::vector<Split<FloatType>>> nodes(count_);
    std::vector<Tree<FloatType>> views;
    for (std::size_t i = 0; i < count_; ++i) {
      for (const auto& [s, ids] : trees[i]) {
        bool right = ids.empty() ? s.nan_right : !s.category_nan_left;
        nodes[i].push_back(
            {s.feature, s.left, s.right, s.threshold,
             !ids.empty() ? Comparison::In
             : s.strict   ? Comparison::Less
                          : Comparison::LessEqual,
             right ? MissingDirection::Right : MissingDirection::Left, ids});
      }
      views.push_back({nodes[i], values[i],
                       static_cast<std::uint32_t>(outputs_[i]), 1,
                       weights_[i]});
    }
    write(views);
  }

 private:
  void serialize_impl(BinaryWriter& writer) const {
    with_descriptor(
        [&](auto model) { detail::WriteForest<FloatType>(writer, model); });
  }
  static DecisionForest deserialize_impl(
      BinaryReader& reader,
      Optimization optimization = Optimization::Balanced) {
    return detail::ReadForest<FloatType, DecisionForest>(reader, optimization);
  }
};
}  // namespace pixie::decision_tree
