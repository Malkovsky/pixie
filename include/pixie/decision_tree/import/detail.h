#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "pixie/decision_tree/detail/validate.h"
#include "pixie/decision_tree/model.h"

namespace pixie::decision_tree::detail {

struct ImportContext {
  std::string location;

  void require(bool valid, const char* field) const {
    if (!valid) {
      throw std::invalid_argument(location + ": invalid or unsupported " +
                                  field);
    }
  }

  ImportContext tree(std::size_t i) const {
    return {location + " tree " + std::to_string(i)};
  }

  template <class Source>
  ModelMetadata metadata(const Source& model, Optimization policy) const {
    require(policy <= Optimization::Scalar, "optimization");
    require(model.feature_names.empty() ||
                model.feature_names.size() == model.num_feature,
            "feature_names");
    return {location, model.objective, model.feature_names, model.extra};
  }
};

// Scratch storage backing the spans in one general Tree during construction.
template <class T>
struct ImportedTree {
  std::vector<Split<T>> splits;
  std::vector<std::vector<std::uint32_t>> categories;
  std::vector<double> values;

  Tree<T> view(const ImportContext& at,
               std::span<const double> leaves,
               std::uint32_t output = 0,
               std::uint32_t width = 1,
               double weight = 1) const {
    at.require(leaves.size() % width == 0 &&
                   leaves.size() / width == splits.size() + 1 &&
                   std::all_of(leaves.begin(), leaves.end(),
                               [](double x) { return std::isfinite(x); }),
               "leaf values");
    // Validate before losing the physical tree index in channel regrouping.
    std::vector<NumericSplit<T>> topology;
    topology.reserve(splits.size());
    for (const auto& s : splits) {
      topology.push_back({s.feature, s.threshold, s.left, s.right});
    }
    try {
      Validate<T>(topology);
    } catch (const std::invalid_argument& e) {
      throw std::invalid_argument(at.location +
                                  ": child topology: " + e.what());
    }
    return {splits, leaves, output, width, weight};
  }
};

// XGBoost and asymmetric CatBoost number leaves and internal nodes together.
template <class IsLeaf>
std::vector<std::int32_t> ImportNodeIds(const ImportContext& at,
                                        std::size_t count,
                                        IsLeaf is_leaf) {
  at.require(count && count <= INT32_MAX, "node count");
  std::vector<std::int32_t> ids(count);
  std::size_t nodes = 0, leaves = 0;
  for (std::size_t i = 0; i < count; ++i) {
    ids[i] = is_leaf(i) ? leaf(leaves++) : node(nodes++);
  }
  at.require(leaves == nodes + 1 && (!nodes || ids.front() == 0),
             "root or child count");
  return ids;
}

}  // namespace pixie::decision_tree::detail
