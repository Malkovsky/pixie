#pragma once

#include "pixie/decision_tree/import/detail.h"

namespace pixie::decision_tree {

/// Saved-model node arrays, rooted at index 0. Both child IDs are -1 for
/// leaves. Scalar leaf values are in split_conditions, vectors in base_weights.
struct XGBoostTree {
  std::vector<std::int32_t> left_children, right_children, split_indices,
      default_left, split_type, categories, categories_nodes,
      categories_segments, categories_sizes;
  std::vector<float> split_conditions, base_weights;
  std::uint32_t size_leaf_vector = 1;
};

/// Saved-model JSON fields, not a dump. Supply the stored base_score, not
/// a margin. Set recoded for any required category remapping. DART weights
/// correspond one-to-one with trees, not boosting rounds.
struct XGBoostModel {
  std::uint32_t num_feature = 0, num_class = 0, num_target = 1,
                num_parallel_tree = 1;
  std::vector<std::string> feature_names;
  std::string objective, extra, booster = "gbtree";
  std::vector<std::int32_t> version, tree_info, iteration_indptr;
  std::vector<float> base_score, weight_drop;
  bool recoded = false;
  std::vector<XGBoostTree> trees;
};

namespace detail {

inline double XGBoostMargin(const ImportContext& at,
                            const std::string& objective,
                            float score) {
  at.require(std::isfinite(score), "base_score");
  if (objective == "binary:logistic" || objective == "reg:logistic") {
    at.require(score > 0 && score < 1, "logistic base_score");
    return -std::log(1.0f / score - 1.0f);
  }
  if (objective == "count:poisson" || objective == "reg:gamma" ||
      objective == "reg:tweedie" || objective == "survival:cox" ||
      objective == "survival:aft") {
    at.require(score > 0, "log-link base_score");
    return std::log(score);
  }
  at.require(objective == "reg:squarederror" || objective == "reg:linear" ||
                 objective == "reg:squaredlogerror" ||
                 objective == "reg:absoluteerror" ||
                 objective == "reg:pseudohubererror" ||
                 objective == "reg:quantileerror" ||
                 objective == "binary:logitraw" ||
                 objective == "binary:hinge" || objective == "multi:softprob" ||
                 objective == "multi:softmax" || objective == "rank:pairwise" ||
                 objective == "rank:ndcg" || objective == "rank:map",
             "objective");
  return score;
}

inline void XGBoostNodes(const ImportContext& at,
                         const XGBoostTree& tree,
                         std::uint32_t features,
                         std::uint32_t width,
                         ImportedTree<float>& out) {
  const auto n = tree.left_children.size();
  at.require(
      tree.right_children.size() == n && tree.split_indices.size() == n &&
          tree.default_left.size() == n && tree.split_conditions.size() == n &&
          (tree.split_type.empty() || tree.split_type.size() == n),
      "node array sizes");
  if (width > 1 || !tree.base_weights.empty()) {
    at.require(tree.base_weights.size() % width == 0 &&
                   tree.base_weights.size() / width == n,
               "base_weights");
  }
  const auto ids =
      ImportNodeIds(at, n, [&](auto i) { return tree.left_children[i] == -1; });
  const auto sets = tree.categories_nodes.size();
  at.require(tree.categories_sizes.size() == sets &&
                 tree.categories_segments.size() == sets,
             "categories arrays");
  out.categories.resize(sets);
  std::size_t k = 0, offset = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const auto type = tree.split_type.empty() ? 0 : tree.split_type[i];
    const auto l = tree.left_children[i], r = tree.right_children[i];
    const auto cut = tree.split_conditions[i];
    const auto direction = tree.default_left[i];
    at.require(direction == 0 || direction == 1, "default_left");
    if (l == -1) {
      at.require(r == -1 && type == 0, "leaf child or split_type");
      if (width == 1) {
        out.values.push_back(cut);
      } else {
        const auto first = tree.base_weights.begin() + i * width;
        out.values.insert(out.values.end(), first, first + width);
      }
      continue;
    }
    at.require(l >= 0 && r >= 0 && std::size_t(l) < n && std::size_t(r) < n,
               "children");
    const auto f = tree.split_indices[i];
    at.require(f >= 0 && std::uint32_t(f) < features, "split_indices");
    Split<float> split{
        std::uint32_t(f),
        ids[l],
        ids[r],
        cut,
        Comparison::Less,
        direction ? MissingDirection::Left : MissingDirection::Right};
    if (type == 1) {
      at.require(k < sets && tree.categories_nodes[k] == std::int32_t(i) &&
                     tree.categories_segments[k] >= 0 &&
                     std::size_t(tree.categories_segments[k]) == offset &&
                     tree.categories_sizes[k] > 0 &&
                     std::size_t(tree.categories_sizes[k]) <=
                         tree.categories.size() - offset,
                 "categories segment");
      auto& set = out.categories[k];
      for (std::int32_t j = 0; j < tree.categories_sizes[k]; ++j) {
        const auto id = tree.categories[offset++];
        at.require(id >= 0 && id < (1 << 24), "float32 category ID");
        set.push_back(id);
      }
      // XGBoost sends set members right, including no NaNs. Swap both
      // children and the default side, not the set itself.
      split = {std::uint32_t(f),
               ids[r],
               ids[l],
               0,
               Comparison::In,
               direction ? MissingDirection::Right : MissingDirection::Left,
               set};
      ++k;
    } else {
      at.require(type == 0, "split_type");
      at.require(!std::isnan(cut), "split_conditions");
    }
    out.splits.push_back(split);
  }
  at.require(k == sets && offset == tree.categories.size(),
             "unused categories");
}

}  // namespace detail

/// Converts a borrowed 1.x, 2.x or 3.x export to an owning float32 model.
/// Numeric ties go right. Pass categorical IDs in [0,2^24) or NaN. Returns
/// raw margins. DART weights fold into leaves unless fuse_weights is false.
/// Throws invalid_argument for malformed or unsupported inputs. General
/// vector leaves require Optimization::Scalar where packed limits apply.
[[nodiscard]] inline Model ImportXGBoost(
    const XGBoostModel& model,
    bool fuse_weights = true,
    Optimization optimization = Optimization::Balanced) {
  const detail::ImportContext source{"xgboost"};
  auto metadata = source.metadata(model, optimization);
  const auto& version = model.version;
  source.require(version.size() == 3 && version[0] >= 1 && version[0] <= 3 &&
                     version[1] >= 0 && version[2] >= 0,
                 "version");
  source.require(!model.recoded, "category recoding");
  const bool dart = model.booster == "dart";
  source.require(dart || model.booster == "gbtree", "booster");
  const auto count = model.trees.size();
  source.require(count && count <= INT32_MAX && model.tree_info.size() == count,
                 "tree_info");
  source.require(model.weight_drop.size() == (dart ? count : 0), "weight_drop");
  source.require(
      model.num_target && (!model.num_class || model.num_target == 1),
      "num_target");
  const auto outputs = std::max(model.num_class, model.num_target);
  const auto width = std::max(1u, model.trees.front().size_leaf_vector);
  source.require(width == 1 || (version[0] >= 2 && width == outputs),
                 "size_leaf_vector");
  const auto groups = outputs / width;
  const auto parallel = model.num_parallel_tree;
  source.require(
      parallel && count % parallel == 0 && (count / parallel) % groups == 0,
      "num_parallel_tree or output groups");
  const auto round = std::size_t(parallel) * groups;
  const auto& ptr = model.iteration_indptr;
  if (!ptr.empty()) {
    source.require(ptr.size() == 1 + count / round, "iteration_indptr length");
    for (std::size_t i = 0; i < ptr.size(); ++i) {
      source.require(ptr[i] == std::int32_t(i * round), "iteration_indptr");
    }
  }
  source.require(
      model.base_score.size() == 1 || (model.base_score.size() == outputs &&
                                       version[0] == 3 && version[1] >= 1),
      "base_score dimensions");
  std::vector<double> bias;
  for (float score : model.base_score) {
    bias.push_back(detail::XGBoostMargin(source, model.objective, score));
  }
  std::vector<detail::ImportedTree<float>> storage(count);
  std::vector<Tree<float>> trees;
  std::vector<std::size_t> seen(groups);
  for (std::size_t i = 0; i < count; ++i) {
    const auto at = source.tree(i);
    const auto& tree = model.trees[i];
    const auto channel = model.tree_info[i];
    at.require(channel >= 0 && std::uint32_t(channel) < groups, "tree_info");
    // Each complete round has exactly parallel trees for every group, in
    // any order. A cumulative count avoids clearing the array each round.
    ++seen[channel];
    at.require(seen[channel] <= (i / round + 1) * parallel, "tree_info");
    at.require(std::max(1u, tree.size_leaf_vector) == width,
               "size_leaf_vector");
    const double weight = dart ? model.weight_drop[i] : 1;
    at.require(std::isfinite(weight) && weight >= 0, "weight_drop");
    auto& out = storage[i];
    detail::XGBoostNodes(at, tree, model.num_feature, width, out);
    trees.push_back(out.view(at, out.values, channel, width, weight));
  }
  // Only broadcast a scalar intercept once the leaf arrays justify the width.
  bias.resize(outputs, bias.front());
  return Model(DecisionForest<float>(
                   {trees, model.num_feature, outputs, bias, 1, fuse_weights},
                   optimization),
               std::move(metadata));
}

}  // namespace pixie::decision_tree
