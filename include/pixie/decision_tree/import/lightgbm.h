#pragma once

#include <bit>

#include "pixie/decision_tree/import/detail.h"

namespace pixie::decision_tree {

/// One native text tree. Internal nodes use zero-based indices. Negative
/// children are complemented leaf indices. Shrinkage is already in leaf_value.
struct LightGBMTree {
  bool is_linear = false;
  std::vector<std::int32_t> split_feature, decision_type, left_child,
      right_child;
  std::vector<double> threshold, leaf_value;
  std::vector<std::uint32_t> cat_boundaries, cat_threshold;
};

/// Native text fields in export order. num_feature is max_feature_idx + 1.
struct LightGBMModel {
  std::uint32_t num_feature = 0, num_class = 1, num_tree_per_iteration = 1;
  /// LightGBM applies this only to transformed predictions. Raw scores sum.
  bool average_output = false;
  std::vector<std::string> feature_names;
  std::string objective, extra;
  std::vector<LightGBMTree> trees;
};

namespace detail {

inline void LightGBMNumeric(const ImportContext& at,
                            Split<double>& split,
                            std::int32_t bits) {
  // MissingType::None replaces NaN with zero before comparing.
  bool left = bits >> 2 ? (bits & 2) != 0 : 0 <= split.threshold;
  split.missing = left ? MissingDirection::Left : MissingDirection::Right;
  if ((bits >> 2) == 1) {
    // LightGBM's kZeroThreshold is a float literal promoted to double.
    // The entire closed zero band takes the default branch. Only a single
    // contiguous left half-line is representable by a Pixie numerical cut.
    constexpr double kZero = 1e-35f;
    if (left) {
      at.require(split.threshold >= std::nextafter(-kZero, -INFINITY),
                 "zero-as-missing threshold");
      split.threshold = std::max(kZero, split.threshold);
    } else {
      at.require(split.threshold <= kZero, "zero-as-missing threshold");
      if (split.threshold >= -kZero) {
        split.threshold = -kZero;
        split.comparison = Comparison::Less;
      }
    }
  }
}

inline void LightGBMCategories(const ImportContext& at,
                               const LightGBMTree& tree,
                               ImportedTree<double>& out) {
  const auto& offsets = tree.cat_boundaries;
  if (offsets.empty()) {
    at.require(tree.cat_threshold.empty(), "cat_threshold");
    return;
  }
  at.require(
      offsets.front() == 0 && offsets.back() == tree.cat_threshold.size(),
      "cat_boundaries");
  out.categories.resize(offsets.size() - 1);
  for (std::size_t k = 0; k < out.categories.size(); ++k) {
    const auto begin = offsets[k], end = offsets[k + 1];
    at.require(begin < end && end <= tree.cat_threshold.size() &&
                   end - begin <= (1u << 26),
               "cat_boundaries");
    for (auto j = begin; j < end; ++j) {
      auto bits = tree.cat_threshold[j];
      while (bits) {
        out.categories[k].push_back((j - begin) * 32 + std::countr_zero(bits));
        bits &= bits - 1;
      }
    }
  }
}

}  // namespace detail

/// Borrows the export for this call and returns an owning float64 model.
/// Numeric ties go left. Category membership goes left, NaN goes right.
/// Throws invalid_argument for malformed trees, linear leaves and missing
/// rules that cannot be represented exactly. Engine capacity limits apply.
[[nodiscard]] inline Model ImportLightGBM(
    const LightGBMModel& model,
    bool fuse_weights = true,
    Optimization optimization = Optimization::Balanced) {
  const detail::ImportContext source{"lightgbm"};
  auto metadata = source.metadata(model, optimization);
  const auto outputs = model.num_tree_per_iteration;
  source.require(outputs && outputs == model.num_class &&
                     !model.trees.empty() && model.trees.size() % outputs == 0,
                 "num_class or num_tree_per_iteration");
  std::vector<detail::ImportedTree<double>> storage(model.trees.size());
  std::vector<Tree<double>> trees;
  for (std::size_t t = 0; t < storage.size(); ++t) {
    const auto at = source.tree(t);
    const auto& input = model.trees[t];
    auto& out = storage[t];
    at.require(!input.is_linear, "is_linear");
    const auto n = input.split_feature.size();
    at.require(input.threshold.size() == n && input.decision_type.size() == n &&
                   input.left_child.size() == n &&
                   input.right_child.size() == n,
               "split array sizes");
    detail::LightGBMCategories(at, input, out);
    std::vector<bool> used(out.categories.size());
    for (std::size_t i = 0; i < n; ++i) {
      const auto bits = input.decision_type[i];
      const auto feature = input.split_feature[i];
      const auto cut = input.threshold[i];
      at.require(bits >= 0 && bits < 12, "decision_type");
      at.require(feature >= 0 &&
                     static_cast<std::uint32_t>(feature) < model.num_feature,
                 "split_feature");
      at.require(!std::isnan(cut), "threshold");
      Split<double> split{static_cast<std::uint32_t>(feature),
                          input.left_child[i], input.right_child[i], cut};
      if (bits & 1) {
        at.require(
            cut >= 0 && cut < out.categories.size() && std::trunc(cut) == cut,
            "category threshold");
        const auto index = static_cast<std::size_t>(cut);
        at.require(!used[index], "duplicate category threshold");
        used[index] = true;
        split.comparison = Comparison::In;
        split.categories = out.categories[index];
        split.missing = MissingDirection::Right;
      } else {
        detail::LightGBMNumeric(at, split, bits);
      }
      out.splits.push_back(split);
    }
    at.require(std::find(used.begin(), used.end(), false) == used.end(),
               "unused cat_boundaries");
    trees.push_back(out.view(at, input.leaf_value, t % outputs));
  }
  return Model(DecisionForest<double>(
                   {trees, model.num_feature, outputs, {}, 1, fuse_weights},
                   optimization),
               std::move(metadata));
}

}  // namespace pixie::decision_tree
