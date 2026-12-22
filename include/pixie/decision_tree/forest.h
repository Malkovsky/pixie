#pragma once

#include <optional>
#include <type_traits>

#include "pixie/decision_tree/detail/compact_forest.h"
#include "pixie/decision_tree/detail/compensation.h"
#include "pixie/decision_tree/detail/forest_io.h"
#include "pixie/decision_tree/detail/packed_bottom.h"
#include "pixie/decision_tree/detail/path_mask.h"

namespace pixie::decision_tree {

/// Immutable compiled forest. Serialization reconstructs weighted predicates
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
  std::optional<detail::PathMaskForest> path_;
  std::optional<detail::CompactForest<FloatType>> compact_;
  std::vector<double> bias_;
  std::size_t width_, count_, leaves_ = 0;
  double scale_, magnitude_ = 0;

 public:
  /// Borrows descriptors through construction. Finite category inputs in
  /// (-1,2^32) truncate toward zero; NaNs follow the split's missing direction.
  /// Throws invalid_argument for malformed topology, predicates or dimensions.
  /// Bias is copied. Pass Optimization to deserialize(reader, optimization) to
  /// choose the index policy independently of the serialized model.
  explicit DecisionForest(ForestDescriptor<FloatType> model,
                          Optimization optimization = Optimization::Balanced)
      : width_(model.feature_count),
        count_(model.trees.size()),
        scale_(model.scale) {
    const auto trees = model.trees;
    if (!model.output_count ||
        (!model.bias.empty() && model.bias.size() != model.output_count)) {
      throw std::invalid_argument("Invalid bias or output count");
    }
    bias_.resize(model.output_count);
    std::copy(model.bias.begin(), model.bias.end(), bias_.begin());
    std::size_t largest = 0;
    for (const auto& tree : trees) {
      const auto count = tree.output_count;
      if (!count || tree.output >= bias_.size() ||
          count > bias_.size() - tree.output || tree.leaves.size() % count ||
          tree.leaves.size() / count != tree.splits.size() + 1) {
        throw std::invalid_argument("Invalid tree output range or leaf count");
      }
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
    if (model.output_count == 1 && largest) {
      compile(trees, optimization == Optimization::Balanced && largest < 32);
    }
    if (!packed_) {
      compact_.emplace(trees);
    }
  }

 private:
  void compile(std::span<const Tree<FloatType>> trees, bool build_path_index) {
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
        const auto value = x * tree.weight;
        values[i].push_back(value);
        bound = std::max(bound, std::abs(value));
      }
      magnitude_ += bound;
    }
    try {
      packed_.emplace(nodes, values);
    } catch (const std::length_error&) {
      return;
    }  // Wider domains use flat instructions.
    if constexpr (std::is_same_v<FloatType, double>) {
      if (build_path_index) {
        try {
          // Bound the optional dense bin-by-tree index for wide domains.
          path_.emplace(nodes, values, 16u << 20);
        } catch (
            const std::length_error&) { /* Packed also handles short batches. */
        }
      }
    }
  }

  std::size_t tree_count_impl() const noexcept { return count_; }
  std::size_t feature_count_impl() const noexcept { return width_; }
  std::size_t output_count_impl() const noexcept { return bias_.size(); }
  std::size_t leaf_count_impl() const noexcept { return leaves_; }
  std::size_t size_bytes_impl() const noexcept {
    return bias_.capacity() * sizeof(double) +
           (packed_ ? packed_->size_bytes() : compact_->size_bytes()) +
           (path_ ? path_->size_bytes() : 0);
  }

  void predict_per_tree_impl(std::span<const FloatType> input,
                             std::size_t rows,
                             std::size_t columns,
                             std::span<double> out) const {
    if (compact_) {
      return compact_->evaluate(input, rows, columns, out, bias_.size(), true,
                                false);
    }
    if constexpr (std::is_same_v<FloatType, double>) {
      if (path_) {
        auto dest = out.begin();
        for (std::size_t i = 0; i < rows; ++i) {
          path_->visit(input.subspan(i * columns, columns),
                       [&](double value) { *dest++ = value; });
        }
        return;
      }
    }
    for (std::size_t i = 0; i < rows; ++i) {
      packed_->contributions(input.subspan(i * columns, columns),
                             out.subspan(i * count_, count_));
    }
  }
  void fast(std::span<const FloatType> input,
            std::size_t rows,
            std::size_t columns,
            std::span<double> out) const {
    if constexpr (std::is_same_v<FloatType, double>) {
#if defined(__AVX512BW__)
      constexpr std::size_t batch = 64;
#elif defined(__AVX2__)
      constexpr std::size_t batch = 256;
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
    }
    packed_->evaluate(input, rows, columns, out);
  }
  void predict_impl(std::span<const FloatType> input,
                    std::size_t rows,
                    std::size_t columns,
                    std::span<double> out,
                    Accumulation accumulation) const {
    const bool accurate = accumulation == Accumulation::Accurate;
    if (compact_) {
      compact_->evaluate(input, rows, columns, out, bias_.size(), false,
                         accurate);
    } else if (accurate && path_ && (rows < 16 || count_ <= 64)) {
      if constexpr (std::is_same_v<FloatType, double>) {
        for (auto& score : out) {
          double sum = 0, correction = 0;
          path_->visit(input.first(columns), [&](double value) {
            detail::AddCompensated(sum, correction, value);
          });
          score = sum + correction;
          input = input.subspan(columns);
        }
      }
    } else if (accurate) {
      detail::Compensated(*packed_, input, rows, columns, out, count_,
                          magnitude_);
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
  void serialize_impl(BinaryWriter& writer) const {
    auto write = [&](std::span<const Tree<FloatType>> trees) {
      detail::WriteForest<FloatType>(
          writer, {trees, width_, bias_.size(), bias_, scale_});
    };
    if (compact_) {
      return compact_->with_views(write);
    }
    auto [trees, values] = packed_->export_model();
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
      views.push_back({nodes[i], values[i]});
    }
    write(views);
  }
  static DecisionForest deserialize_impl(
      BinaryReader& reader,
      Optimization optimization = Optimization::Balanced) {
    return detail::ReadForest<FloatType, DecisionForest>(reader, optimization);
  }
};
}  // namespace pixie::decision_tree
