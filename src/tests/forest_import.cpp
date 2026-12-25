#include <gtest/gtest.h>

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "pixie/decision_tree/import/catboost.h"
#include "pixie/decision_tree/import/lightgbm.h"
#include "pixie/decision_tree/import/xgboost.h"

namespace pixie::decision_tree {
namespace {

using Scores = std::vector<double>;

template <class T>
Scores Predict(const Model& model,
               const std::vector<T>& rows,
               std::size_t limit = SIZE_MAX) {
  const auto width = model.feature_count();
  const auto n = rows.size() / width;
  Scores result(n * model.output_count());
  model.predict<T>(rows, n, width, result, Accumulation::Fast, limit);
  return result;
}

LightGBMModel LightStump(int decision, double cut) {
  LightGBMModel model;
  model.num_feature = 1;
  model.trees.push_back(
      {false, {0}, {decision}, {-1}, {-2}, {cut}, {1, 2}, {}, {}});
  return model;
}

TEST(ForestImport, LightGBMPrecisionAndMissingRules) {
  const double cut = std::nextafter(1., 2.);
  const auto model = ImportLightGBM(LightStump(8, cut));
  EXPECT_FALSE(model.is_float32());
  EXPECT_EQ(Predict<double>(model, {cut, std::nextafter(cut, 2.), NAN}),
            (Scores{1, 2, 2}));
  // MissingType::None treats NaN as zero, independent of default_left.
  EXPECT_EQ(Predict<double>(ImportLightGBM(LightStump(2, -1)), {NAN}),
            (Scores{2}));
  EXPECT_EQ(Predict<double>(ImportLightGBM(LightStump(0, 0)), {NAN}),
            (Scores{1}));
  constexpr double z = 1e-35f;
  const Scores rows{-2 * z, -z, -0., +0., z, 2 * z, NAN};
  EXPECT_EQ(Predict(ImportLightGBM(LightStump(4, 0)), rows),
            (Scores{1, 2, 2, 2, 2, 2, 2}));
  EXPECT_EQ(Predict(ImportLightGBM(LightStump(6, 0)), rows),
            (Scores{1, 1, 1, 1, 1, 2, 1}));
  EXPECT_THROW((void)ImportLightGBM(LightStump(4, 1)), std::invalid_argument);
  EXPECT_THROW((void)ImportLightGBM(LightStump(6, -1)), std::invalid_argument);
}

TEST(ForestImport, LightGBMCategoriesChannelsAndRawSum) {
  auto input = LightStump(9, 0);
  input.feature_names = {"kind"};
  input.trees[0].cat_boundaries = {0, 2};
  input.trees[0].cat_threshold = {1, 1u << 31};
  input.num_tree_per_iteration = input.num_class = 2;
  input.average_output = true;
  for (double value : {4., 8., 16.}) {
    input.trees.emplace_back().leaf_value = {value};
  }
  const auto model = ImportLightGBM(input);
  input = {};
  EXPECT_EQ(model.metadata().feature_names.front(), "kind");
  EXPECT_EQ(model.metadata().source, "lightgbm");
  EXPECT_EQ(Predict<double>(model, {-1, -0., 62, 63.9, NAN}),
            (Scores{10, 20, 9, 20, 10, 20, 9, 20, 10, 20}));
  EXPECT_EQ(Predict<double>(model, {63}, 3), (Scores{9, 4}));
}

TEST(ForestImport, RejectMalformedLightGBM) {
  auto input = LightStump(1, 0);
  input.trees.front().cat_boundaries = {0, 1};
  EXPECT_THROW((void)ImportLightGBM(input), std::invalid_argument);
  input = LightStump(0, 0);
  input.trees.front().left_child = {0};
  try {
    (void)ImportLightGBM(input);
    FAIL() << "cyclic child accepted";
  } catch (const std::invalid_argument& e) {
    EXPECT_NE(std::string(e.what()).find("lightgbm tree 0: child"),
              std::string::npos);
  }
  input = LightStump(12, 0);
  EXPECT_THROW((void)ImportLightGBM(input), std::invalid_argument);
  input = LightStump(0, 0);
  input.trees.front().is_linear = true;
  EXPECT_THROW((void)ImportLightGBM(input), std::invalid_argument);
}

XGBoostModel XGStump() {
  XGBoostModel input;
  input.num_feature = 1;
  input.version = {3, 1, 0};
  input.objective = "reg:squarederror";
  input.base_score = {0};
  input.tree_info = {0};
  auto& tree = input.trees.emplace_back();
  tree.left_children = {2, -1, -1};
  tree.right_children = {1, -1, -1};
  tree.default_left = {1, 0, 0};
  tree.split_indices = {0, 0, 0};
  tree.split_conditions = {0, 2, 1};
  return input;
}

TEST(ForestImport, XGBoostObjectiveLinks) {
  auto input = XGStump();
  input.base_score = {0.25f};
  for (auto objective :
       {"reg:squarederror", "reg:linear", "reg:squaredlogerror",
        "reg:absoluteerror", "reg:pseudohubererror", "reg:quantileerror",
        "binary:logitraw", "binary:hinge", "multi:softprob", "multi:softmax",
        "rank:pairwise", "rank:ndcg", "rank:map"}) {
    input.objective = objective;
    EXPECT_EQ(Predict<float>(ImportXGBoost(input), {1}, 0), Scores{0.25})
        << objective;
  }
  for (auto objective : {"count:poisson", "reg:gamma", "reg:tweedie",
                         "survival:cox", "survival:aft"}) {
    input.objective = objective;
    EXPECT_EQ(ImportXGBoost(input).bias()[0], std::log(0.25f)) << objective;
  }
  input.base_score = {0};
  EXPECT_THROW((void)ImportXGBoost(input), std::invalid_argument);
  input.objective = "reg:logistic";
  for (float score : {0.f, 1.f}) {
    input.base_score = {score};
    EXPECT_THROW((void)ImportXGBoost(input), std::invalid_argument);
  }
}

TEST(ForestImport, XGBoostRejectsInconsistentLayout) {
  auto reject = [](const XGBoostModel& input) {
    EXPECT_THROW((void)ImportXGBoost(input), std::invalid_argument);
  };
  for (auto version :
       {std::vector<int>{3}, {0, 0, 0}, {4, 0, 0}, {3, -1, 0}, {3, 0, -1}}) {
    auto input = XGStump();
    input.version = version;
    reject(input);
  }
  for (int channel : {-1, 1}) {
    auto input = XGStump();
    input.tree_info = {channel};
    reject(input);
  }
  auto input = XGStump();
  input.num_parallel_tree = 0;
  reject(input);
  input.num_parallel_tree = 2;
  reject(input);
  input.num_parallel_tree = 1;
  input.num_target = 0;
  reject(input);
  input.num_target = 2;
  reject(input);
  input.num_class = 2;
  reject(input);
  input.num_target = 1;
  input.trees[0].size_leaf_vector = 3;
  reject(input);
  input.trees[0].size_leaf_vector = 2;
  input.version = {1, 0, 0};
  reject(input);
  input = XGStump();
  input.booster = "dart";
  for (float weight : {-1.f, INFINITY}) {
    input.weight_drop = {weight};
    reject(input);
  }
  input = XGStump();
  input.tree_info.clear();
  reject(input);
  input.trees.clear();
  reject(input);
}

TEST(ForestImport, XGBoostRejectsMismatchedNodeArrays) {
  auto reject = [](auto mutate) {
    auto input = XGStump();
    mutate(input.trees[0]);
    EXPECT_THROW((void)ImportXGBoost(input), std::invalid_argument);
  };
  reject([](auto& t) { t.right_children.pop_back(); });
  reject([](auto& t) { t.default_left.pop_back(); });
  reject([](auto& t) { t.split_indices.pop_back(); });
  reject([](auto& t) { t.split_conditions.pop_back(); });
  reject([](auto& t) { t.split_type = {0}; });
  reject([](auto& t) { t.base_weights = {1}; });
  reject([](auto& t) { t.default_left[0] = 2; });
  reject([](auto& t) { t.right_children[2] = 0; });
  reject([](auto& t) { t.split_type = {0, 1, 0}; });
  reject([](auto& t) { t.categories_sizes = {1}; });
  reject([](auto& t) { t.categories_segments = {0}; });
  reject([](auto& t) { t.left_children[0] = -1; });
  reject([](auto& t) { t.left_children = {-1, 2, -1}; });
  for (int bad : {-2, 3}) {
    reject([&](auto& t) { t.left_children[0] = bad; });
    reject([&](auto& t) { t.right_children[0] = bad; });
    reject([&](auto& t) { t.split_indices[0] = bad; });
  }
  reject([](auto& t) { t.split_type = {1, 0, 0}; });
  reject([](auto& t) { t.categories = {1}; });
  reject([](auto& t) { t.split_conditions[1] = INFINITY; });
}

TEST(ForestImport, LightGBMRejectsMalformedArraysAndCategories) {
  auto reject = [](auto mutate) {
    auto input = LightStump(1, 0);
    auto& t = input.trees.front();
    t.cat_threshold = {1};
    t.cat_boundaries = {0, 1};
    mutate(t);
    EXPECT_THROW((void)ImportLightGBM(input), std::invalid_argument);
  };
  reject([](auto& t) { t.cat_boundaries = {1, 1}; });
  reject([](auto& t) { t.cat_boundaries = {0, 2}; });
  reject([](auto& t) { t.cat_boundaries = {0, 0, 1}; });
  reject([](auto& t) { t.cat_boundaries = {0, 2, 1}; });
  reject([](auto& t) { t.threshold.clear(); });
  reject([](auto& t) { t.left_child.clear(); });
  reject([](auto& t) { t.right_child.clear(); });
  reject([](auto& t) { t.decision_type.clear(); });
  for (int bad : {-1, 12}) {
    reject([&](auto& t) { t.decision_type[0] = bad; });
    reject([&](auto& t) { t.split_feature[0] = bad; });
  }
  auto input = LightStump(0, 0);
  input.num_tree_per_iteration = 0;
  EXPECT_THROW((void)ImportLightGBM(input), std::invalid_argument);
  input.num_tree_per_iteration = 2;
  EXPECT_THROW((void)ImportLightGBM(input), std::invalid_argument);
  input.num_class = 2;
  EXPECT_THROW((void)ImportLightGBM(input), std::invalid_argument);
  input.trees.clear();
  EXPECT_THROW((void)ImportLightGBM(input), std::invalid_argument);
}

TEST(ForestImport, XGBoostStrictCutAndBaseMargins) {
  auto input = XGStump();
  input.objective = "binary:logistic";
  input.base_score = {0.25f};
  const auto model = ImportXGBoost(input);
  EXPECT_TRUE(model.is_float32());
  EXPECT_EQ(model.bias()[0], -std::log(3.f));
  Scores values(4);
  model.predict_per_tree<float>(std::vector<float>{-1, -0.f, +0.f, NAN}, 4, 1,
                                values);
  EXPECT_EQ(values, (Scores{1, 2, 2, 1}));
  input.objective = "binary:logitraw";
  EXPECT_EQ(ImportXGBoost(input).bias()[0], 0.25);
  input.objective = "count:poisson";
  EXPECT_EQ(ImportXGBoost(input).bias()[0], std::log(0.25f));
}

TEST(ForestImport, XGBoostMembershipAndDefaultAreIndependent) {
  auto input = XGStump();
  auto& tree = input.trees.front();
  tree.split_conditions[0] = NAN;
  tree.split_type = {1, 0, 0};
  tree.categories_nodes = {0};
  tree.categories_segments = {0};
  tree.categories_sizes = {2};
  tree.categories = {1, 16777215};
  for (int bad : {-1, 1}) {
    tree.categories_segments[0] = bad;
    EXPECT_THROW((void)ImportXGBoost(input), std::invalid_argument);
  }
  tree.categories_segments[0] = 0;
  tree.categories_sizes[0] = 0;
  EXPECT_THROW((void)ImportXGBoost(input), std::invalid_argument);
  tree.categories_sizes[0] = 2;
  tree.categories_nodes[0] = 1;
  EXPECT_THROW((void)ImportXGBoost(input), std::invalid_argument);
  tree.categories_nodes[0] = 0;
  tree.categories[0] = -1;
  EXPECT_THROW((void)ImportXGBoost(input), std::invalid_argument);
  tree.categories[0] = 1;
  EXPECT_EQ(Predict<float>(ImportXGBoost(input), {0, 1, 2, 16777215, NAN}),
            (Scores{1, 2, 1, 2, 1}));
  tree.default_left[0] = 0;
  EXPECT_EQ(Predict<float>(ImportXGBoost(input), {NAN}), (Scores{2}));
  tree.categories[1] = 16777216;
  EXPECT_THROW((void)ImportXGBoost(input), std::invalid_argument);
  tree.categories.clear();
  EXPECT_THROW((void)ImportXGBoost(input), std::invalid_argument);
}

TEST(ForestImport, XGBoostParallelDartOrderAndWeights) {
  auto input = XGStump();
  input.booster = "dart";
  input.objective = "multi:softprob";
  input.num_parallel_tree = input.num_class = 2;
  input.base_score = {4, 8};
  input.tree_info = {1, 0, 1, 0};
  input.iteration_indptr = {0, 4};
  input.weight_drop = {0, 0.5f, 1, 0.25f};
  input.trees.assign(4, XGStump().trees.front());
  for (bool fuse : {false, true}) {
    const auto model = ImportXGBoost(input, fuse);
    EXPECT_EQ(model.fuse_weights(), fuse);
    EXPECT_EQ(Predict<float>(model, {0}, 0), (Scores{4, 8}));
    EXPECT_EQ(Predict<float>(model, {0}, 2), (Scores{5, 8}));
    EXPECT_EQ(Predict<float>(model, {0}), (Scores{5.5, 10}));
    Scores values(4);
    model.predict_per_tree<float>(std::vector<float>{0}, 1, 1, values);
    EXPECT_EQ(values, fuse ? (Scores{0, 1, 2, 0.5}) : (Scores{2, 2, 2, 2}));
  }
  input.iteration_indptr.back() = 3;
  EXPECT_THROW((void)ImportXGBoost(input), std::invalid_argument);
}

TEST(ForestImport, XGBoostVectorLeavesAndUnsupportedVariants) {
  auto input = XGStump();
  input.num_target = 2;
  input.trees.front().size_leaf_vector = 2;
  input.trees.front().base_weights = {0, 0, 3, 4, 5, 6};
  const auto model = ImportXGBoost(input, true, Optimization::Scalar);
  EXPECT_EQ(Predict<float>(model, {-1, 0}), (Scores{5, 6, 3, 4}));
  input.num_target = input.trees.front().size_leaf_vector = UINT32_MAX;
  EXPECT_THROW((void)ImportXGBoost(input), std::invalid_argument);
  input = XGStump();
  input.booster = "gblinear";
  EXPECT_THROW((void)ImportXGBoost(input), std::invalid_argument);
  input = XGStump();
  input.recoded = true;
  EXPECT_THROW((void)ImportXGBoost(input), std::invalid_argument);
  input = XGStump();
  input.version[0] = 100;
  EXPECT_THROW((void)ImportXGBoost(input), std::invalid_argument);
  input = XGStump();
  input.objective = "unknown";
  EXPECT_THROW((void)ImportXGBoost(input), std::invalid_argument);
}

TEST(ForestImport, RejectInvalidSymmetricExports) {
  CatBoostModel input;
  input.num_feature = 1;
  input.float_features = {{0, 0, "AsIs"}};
  input.bias = {1, 2};
  input.trees.emplace_back().leaf_values = {3, 4};
  auto reject = [&](auto mutate) {
    auto invalid = input;
    mutate(invalid);
    EXPECT_THROW((void)ImportCatBoost(invalid), std::invalid_argument);
  };
  reject([](auto& m) { m.feature_names = {"a", "b"}; });
  reject([](auto& m) { m.scale = INFINITY; });
  reject([](auto& m) { m.bias.clear(); });
  reject([](auto& m) { m.bias[0] = NAN; });
  reject([](auto& m) { m.float_features[0].flat_feature_index = 1; });
  reject([](auto& m) { m.float_features.push_back({1, 0, "AsFalse"}); });
  reject([](auto& m) { m.float_features[0].nan_value_treatment = "invalid"; });
  reject([](auto& m) { m.trees[0].leaf_values.pop_back(); });
  reject([](auto& m) { m.trees[0].leaf_values.clear(); });
  reject([](auto& m) { m.trees[0].leaf_values[0] = NAN; });
  reject([](auto& m) { m.trees[0].splits.resize(64); });
}

TEST(ForestImport, CatBoostLevelsAndVectorLeaves) {
  CatBoostModel input;
  input.num_feature = 3;
  input.float_features = {{1, 0, "AsTrue"}, {0, 1, "AsFalse"}};
  input.bias = {10, 20};
  input.scale = 2;
  auto& tree = input.trees.emplace_back();
  tree.splits = {{"FloatFeature", 0, 1}, {"FloatFeature", 1, 0}};
  tree.leaf_values = {0, 1, 2, 3, 4, 5, 6, 7};
  const auto model = ImportCatBoost(input, false);
  EXPECT_TRUE(model.is_oblivious());
  EXPECT_FALSE(model.fuse_weights());
  EXPECT_EQ(Predict<float>(model, {0, 1, 9, 0, 2, 9, NAN, NAN, 9, 1, 2, 9}),
            (Scores{10, 22, 14, 26, 18, 30, 22, 34}));
  tree.splits[0].split_type = "OnlineCtr";
  EXPECT_THROW((void)ImportCatBoost(input), std::invalid_argument);
  tree.splits[0].split_type = "OneHotFeature";
  EXPECT_THROW((void)ImportCatBoost(input), std::invalid_argument);
}

TEST(ForestImport, CatBoostAsymmetricTopology) {
  CatBoostModel input;
  input.num_feature = 1;
  input.float_features = {{0, 0, "AsIs"}};
  auto& tree = input.trees.emplace_back();
  tree.nodes = {{{"FloatFeature", 0, 1}, 2, 1, {}},
                {{}, -1, -1, {8}},
                {{"FloatFeature", 0, -1}, 3, 4, {}},
                {{}, -1, -1, {4}},
                {{}, -1, -1, {6}}};
  const auto model = ImportCatBoost(input);
  EXPECT_FALSE(model.is_oblivious());
  EXPECT_EQ(Predict<float>(model, {NAN, -1, 1, 2}), (Scores{4, 4, 6, 8}));
  auto reject = [&](auto mutate) {
    auto invalid = input;
    mutate(invalid.trees.front());
    EXPECT_THROW((void)ImportCatBoost(invalid), std::invalid_argument);
  };
  reject([](auto& t) { t.splits.resize(1); });
  reject([](auto& t) { t.leaf_values = {1}; });
  reject([](auto& t) { t.nodes[1].right = 2; });
  reject([](auto& t) { t.nodes[1].value.clear(); });
  reject([](auto& t) { t.nodes[0].value = {1}; });
  reject([](auto& t) { t.nodes[0].left = 5; });
  reject([](auto& t) { t.nodes[0].left = -2; });
  reject([](auto& t) { t.nodes[0].right = -2; });
  tree.nodes[0].right = 5;
  EXPECT_THROW((void)ImportCatBoost(input), std::invalid_argument);
  tree.nodes[0].right = 2;
  EXPECT_THROW((void)ImportCatBoost(input), std::invalid_argument);
}

}  // namespace
}  // namespace pixie::decision_tree
