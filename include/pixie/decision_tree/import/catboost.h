#pragma once

#include <limits>
#include <map>
#include <set>

#include "pixie/decision_tree/import/detail.h"

namespace pixie::decision_tree {

/// Zero-based JSON float feature number and corresponding dense input column.
struct CatBoostFeature {
  std::uint32_t feature_index = 0, flat_feature_index = 0;
  std::string nan_value_treatment = "AsIs";
};

/// A JSON split. Only FloatFeature has a direct dense input mapping.
struct CatBoostSplit {
  std::string split_type = "FloatFeature";
  std::uint32_t float_feature_index = 0;
  float border = 0;
};

/// Asymmetric JSON node. Both children are zero-based node IDs, or both
/// are -1 for a leaf with a nonempty output vector and no split.
struct CatBoostNode {
  CatBoostSplit split;
  std::int32_t left = -1, right = -1;
  std::vector<double> value;
};

/// Supply splits and leaf_values in original JSON order for symmetric trees,
/// or nodes rooted at index 0 for asymmetric trees. Leaf channels are adjacent.
struct CatBoostTree {
  std::vector<CatBoostSplit> splits;
  std::vector<double> leaf_values;
  std::vector<CatBoostNode> nodes;
};

/// Numerical CatBoost JSON export. Bias length defines the output count.
/// Adapters must reject feature pipelines requiring preprocessing rather
/// than relabel their predicates as float features.
struct CatBoostModel {
  std::uint32_t num_feature = 0;
  std::vector<std::string> feature_names;
  std::string objective, extra;
  std::vector<CatBoostFeature> float_features;
  double scale = 1;
  std::vector<double> bias = {0};
  std::vector<CatBoostTree> trees;
};

/// Borrows the descriptor through conversion. Returns an owning float32
/// model. Right turns require x > border, or NaN with AsTrue treatment.
/// Symmetric level i controls bit i of the leaf index, least significant
/// first. Throws invalid_argument for malformed or unsupported exports.
/// Packed capacity limits apply to asymmetric trees.
[[nodiscard]] inline Model ImportCatBoost(
    const CatBoostModel& model,
    bool fuse_weights = true,
    Optimization optimization = Optimization::Balanced) {
  const detail::ImportContext source{"catboost"};
  auto metadata = source.metadata(model, optimization);
  source.require(!model.trees.empty(), "trees");
  const auto finite = [](double x) { return std::isfinite(x); };
  source.require(finite(model.scale) && !model.bias.empty() &&
                     model.bias.size() <= UINT32_MAX &&
                     std::all_of(model.bias.begin(), model.bias.end(), finite),
                 "scale_and_bias");
  const auto width = static_cast<std::uint32_t>(model.bias.size());
  std::map<std::uint32_t, ObliviousLevel<float>> features;
  std::set<std::uint32_t> columns;
  for (const auto& feature : model.float_features) {
    const auto column = feature.flat_feature_index;
    const auto& nan = feature.nan_value_treatment;
    source.require(column < model.num_feature && columns.insert(column).second,
                   "flat_feature_index");
    source.require(nan == "AsIs" || nan == "AsFalse" || nan == "AsTrue",
                   "nan_value_treatment");
    ObliviousLevel<float> level{
        column, 0, Comparison::LessEqual,
        nan == "AsTrue" ? MissingDirection::Right : MissingDirection::Left};
    source.require(features.emplace(feature.feature_index, level).second,
                   "duplicate feature_index");
  }
  auto predicate = [&](const detail::ImportContext& at,
                       const CatBoostSplit& split) {
    at.require(split.split_type == "FloatFeature",
               "split_type (only FloatFeature supported)");
    const auto it = features.find(split.float_feature_index);
    at.require(it != features.end(), "float_feature_index");
    at.require(std::isfinite(split.border), "border");
    auto level = it->second;
    level.threshold = split.border;
    return level;
  };
  if (model.trees.front().nodes.empty()) {
    std::vector<std::vector<ObliviousLevel<float>>> levels(model.trees.size());
    std::vector<ObliviousTree<float>> trees;
    for (std::size_t t = 0; t < levels.size(); ++t) {
      const auto at = source.tree(t);
      const auto& input = model.trees[t];
      const auto depth = input.splits.size();
      at.require(input.nodes.empty(), "mixed tree formats");
      at.require(
          depth < std::numeric_limits<std::size_t>::digits &&
              input.leaf_values.size() % width == 0 &&
              input.leaf_values.size() / width == (std::size_t{1} << depth) &&
              std::all_of(input.leaf_values.begin(), input.leaf_values.end(),
                          finite),
          "leaf_values");
      for (const auto& split : input.splits) {
        levels[t].push_back(predicate(at, split));
      }
      trees.push_back({levels[t], input.leaf_values});
    }
    return Model(
        ObliviousForest<float>(trees, model.bias, model.scale, fuse_weights),
        std::move(metadata), model.num_feature);
  }
  std::vector<detail::ImportedTree<float>> storage(model.trees.size());
  std::vector<Tree<float>> trees;
  for (std::size_t t = 0; t < storage.size(); ++t) {
    const auto at = source.tree(t);
    const auto& input = model.trees[t];
    auto& out = storage[t];
    at.require(input.splits.empty() && input.leaf_values.empty(),
               "mixed tree formats");
    const auto& nodes = input.nodes;
    const auto ids = detail::ImportNodeIds(
        at, nodes.size(), [&](auto i) { return nodes[i].left == -1; });
    for (const auto& n : nodes) {
      if (n.left == -1) {
        at.require(n.right == -1 && n.value.size() == width,
                   "leaf value or child");
        out.values.insert(out.values.end(), n.value.begin(), n.value.end());
      } else {
        at.require(n.value.empty() && n.left >= 0 && n.right >= 0 &&
                       std::size_t(n.left) < ids.size() &&
                       std::size_t(n.right) < ids.size(),
                   "children");
        const auto level = predicate(at, n.split);
        out.splits.push_back({level.feature, ids[n.left], ids[n.right],
                              level.threshold, level.comparison,
                              level.missing});
      }
    }
    trees.push_back(out.view(at, out.values, 0, width));
  }
  return Model(DecisionForest<float>({trees, model.num_feature, width,
                                      model.bias, model.scale, fuse_weights},
                                     optimization),
               std::move(metadata));
}

}  // namespace pixie::decision_tree
