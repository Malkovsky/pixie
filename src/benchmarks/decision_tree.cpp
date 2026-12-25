#include <benchmark/benchmark.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <limits>
#include <random>
#include <set>
#include <span>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

#include "decision_tree_workloads.h"
#include "pixie/decision_tree/implementations.h"

namespace pixie::decision_tree {
namespace {

template <class T>
struct MixedFixture {
  std::vector<std::vector<detail::MixedSplit<T>>> trees;
  std::vector<T> rows;
  std::vector<uint32_t> expected;
  unsigned n = 0, w = 0;
};

enum class Domain { Ordinary, Sparse, Categories, Cuts };

template <class T>
void SetDomain(MixedFixture<T>& data, Domain domain) {
  if (domain == Domain::Ordinary) {
    return;
  }
  // Add one independent column. Only roots change, leaving 29 ordinary
  // splits per tree even when every tree contributes a distinct cut.
  const unsigned feature = data.w++;
  auto id = [](unsigned i) { return 1000000u + 1009u * i; };
  std::vector<T> rows(data.n * data.w);
  for (unsigned i = 0; i < data.n; ++i) {
    auto* row = rows.data() + i * data.w;
    std::copy_n(data.rows.data() + i * feature, feature, row);
    const unsigned x = (i * 619) % 1024;
    row[feature] =
        domain == Domain::Cuts ? x : id(domain == Domain::Sparse ? x % 8 : x);
  }
  data.rows.swap(rows);
  const unsigned roots = domain == Domain::Cuts     ? data.trees.size()
                         : domain == Domain::Sparse ? 1
                                                    : 10;
  for (unsigned t = 0; t < roots; ++t) {
    auto& [s, ids] = data.trees[t].front();
    s = {feature, T(2 * t), s.left, s.right};
    ids.clear();
    if (domain != Domain::Cuts) {
      // Ten membership bits distinguish 1023 explicit IDs plus one unseen ID.
      for (unsigned i = 0; i < (domain == Domain::Sparse ? 8u : 1024u); ++i) {
        if (!(i & (1u << t))) {
          ids.push_back(id(i));
        }
      }
    }
  }
}

// Compute reference IDs independently of the encoders. Statistics describe
// only held-out rows. leaves32 measures divergence, not the number of tiles.
template <class T>
MixedFixture<T> Workload(benchmark::State& state,
                         const workloads::Profile& p,
                         Domain domain) {
  MixedFixture<T> data;
  workloads::Generate<T>(p, data);
  SetDomain(data, domain);
  const unsigned first = data.n / 2;
  data.expected.resize(data.n * p.trees);
  size_t depth = 0, early = 0, distinct = 0, splits = 0, categories = 0;
  std::set<std::tuple<unsigned, T, bool, bool>> cuts;
  std::vector<unsigned> seen(p.leaves);
  for (unsigned t = 0; t < p.trees; ++t) {
    const auto& tree = data.trees[t];
    splits += tree.size();
    for (const auto& [s, ids] : tree) {
      if (ids.empty()) {
        cuts.emplace(s.feature, s.threshold, s.strict, s.nan_right);
      } else {
        ++categories;
      }
    }
    std::fill(seen.begin(), seen.end(), 0);
    for (unsigned i = first; i < data.n; ++i) {
      int node = 0;
      unsigned steps = 0;
      while (node >= 0) {
        const auto& [s, ids] = tree.at(node);
        const T x = data.rows[i * data.w + s.feature];
        bool left;
        if (!ids.empty()) {
          left = std::isfinite(x) &&
                 std::find(ids.begin(), ids.end(), uint32_t(x)) != ids.end();
        } else {
          left = std::isnan(x)
                     ? !s.nan_right
                     : (s.strict ? x < s.threshold : x <= s.threshold);
        }
        node = left ? s.left : s.right;
        ++steps;
      }
      data.expected[i * p.trees + t] = ~node;
      depth += steps;
      early += steps == 1;
      const unsigned group = 1 + (i - first) / 32;
      distinct += seen.at(~node) != group;
      seen[~node] = group;
    }
  }
  const double paths = (data.n - first) * p.trees;
  state.counters["depth"] = depth / paths;
  state.counters["root_exit"] = early / paths;
  state.counters["leaves32"] = distinct * 32 / paths;
  state.counters["cat_fraction"] = double(categories) / splits;
  state.counters["cut_reuse"] =
      cuts.empty() ? 0 : double(splits - categories) / cuts.size();
  state.counters["splits"] = splits;
  return data;
}

template <class T>
void Score(benchmark::State& state,
           const workloads::Profile& profile,
           unsigned batch,
           Accumulation mode,
           Domain domain,
           Optimization optimization,
           size_t tree_limit) {
  try {
    auto data = Workload<T>(state, profile, domain);
    const unsigned first = data.n / 2;
    std::vector<std::vector<double>> values(data.trees.size());
    std::mt19937 rng(481);
    for (size_t t = 0; t < values.size(); ++t) {
      values[t].resize(data.trees[t].size() + 1);
      for (double& value : values[t]) {
        value = double(rng()) / 1234567.;
      }
    }
    const auto start = std::chrono::steady_clock::now();
    auto forest = [&] {
      std::vector<std::vector<Split<T>>> nodes(values.size());
      std::vector<Tree<T>> trees;
      for (size_t t = 0; t < values.size(); ++t) {
        for (const auto& [s, ids] : data.trees[t]) {
          nodes[t].push_back({s.feature, s.left, s.right, s.threshold,
                              !ids.empty() ? Comparison::In
                              : s.strict   ? Comparison::Less
                                           : Comparison::LessEqual,
                              !ids.empty() || s.nan_right
                                  ? MissingDirection::Right
                                  : MissingDirection::Left,
                              ids});
        }
        trees.push_back({nodes[t], values[t]});
      }
      return DecisionForest<T>({.trees = trees, .feature_count = data.w},
                               optimization);
    }();
    const auto elapsed = std::chrono::steady_clock::now() - start;
    const auto selected = std::min(tree_limit, values.size());
    std::vector<double> out(data.n);
    auto score = [&] {
      for (unsigned i = first; i < data.n; i += batch) {
        unsigned n = std::min(batch, data.n - i);
        auto rows = std::span(data.rows).subspan(i * data.w, n * data.w);
        auto result = std::span(out).subspan(i, n);
        forest.predict(rows, n, data.w, result, mode, tree_limit);
      }
    };
    score();
    for (size_t i = first; i < data.n; ++i) {
      double expected = 0;
      long double precise = 0;
      for (size_t t = 0; t < selected; ++t) {
        const auto value = values[t].at(data.expected[i * values.size() + t]);
        expected += value;
        precise += value;
      }
      if (mode == Accumulation::Accurate
              ? !(std::abs(out[i] - precise) <=
                  4 * std::numeric_limits<double>::epsilon() * precise)
              : out[i] != expected) {
        state.SkipWithError("Incorrect forest sum");
        return;
      }
    }
    for (auto _ : state) {
      score();
      benchmark::ClobberMemory();
    }
    const size_t evaluations = (data.n - first) * selected;
    state.counters["shared_bytes"] = 0;
    state.counters["bytes"] = sizeof(forest) + forest.size_bytes();
    state.counters["build_ns"] =
        std::chrono::duration<double, std::nano>(elapsed).count();
    state.counters["time/row"] = benchmark::Counter(
        data.n - first, benchmark::Counter::kIsIterationInvariantRate |
                            benchmark::Counter::kInvert);
    state.counters["time/tree"] = benchmark::Counter(
        evaluations, benchmark::Counter::kIsIterationInvariantRate |
                         benchmark::Counter::kInvert);
    state.SetItemsProcessed(state.iterations() * evaluations);
  } catch (const std::exception& e) {
    state.SkipWithError(e.what());
  }
}

void RegisterWideDomain() {
  static constexpr workloads::Profile profile{
      "wide_domain", 512, 31, 16, workloads::Growth::Depth, 4, 10, 35};
  auto add = [](const char* name, Domain domain) {
    for (unsigned batch : {1u, 256u}) {
      const auto prefix = std::string("wide_domain/") + name + "/";
      const auto suffix = "/" + std::to_string(batch);
      benchmark::RegisterBenchmark(
          (prefix + "public" + suffix).c_str(), Score<double>, profile, batch,
          Accumulation::Fast, domain, Optimization::Balanced, SIZE_MAX);
      benchmark::RegisterBenchmark(
          (prefix + "scalar" + suffix).c_str(), Score<double>, profile, batch,
          Accumulation::Fast, domain, Optimization::Scalar, SIZE_MAX);
      if (domain == Domain::Ordinary) {
        benchmark::RegisterBenchmark(
            (prefix + "prefix257" + suffix).c_str(), Score<double>, profile,
            batch, Accumulation::Fast, domain, Optimization::Balanced, 257u);
      }
    }
  };
  add("ordinary", Domain::Ordinary);
  add("sparse", Domain::Sparse);
  add("categories", Domain::Categories);
  add("cuts", Domain::Cuts);
}

template <class T>
void RegisterSuite() {
  for (const auto& p : workloads::profiles) {
    // Only wide exceeds 128 feature-kind pairs across the model: its 96
    // sampled features are drawn separately for each tree from 1024 columns.
    const auto optimization = std::string_view(p.name) == "wide"
                                  ? Optimization::Scalar
                                  : Optimization::Balanced;
    const std::string prefix =
        std::string("suite/") + p.name + (sizeof(T) == 4 ? "/f32/" : "/f64/") +
        (optimization == Optimization::Scalar ? "scalar/" : "forest/");
    auto add = [&](const char* name, unsigned batch, Accumulation mode) {
      benchmark::RegisterBenchmark((prefix + name).c_str(), Score<T>, p, batch,
                                   mode, Domain::Ordinary, optimization,
                                   SIZE_MAX);
    };
    add("fast", 1024, Accumulation::Fast);
    add("accurate", 1024, Accumulation::Accurate);
    add("fast/1", 1, Accumulation::Fast);
    if (p.leaves <= 32) {
      add("fast/100", 100, Accumulation::Fast);
    }
  }
}

template <class T>
void ScoreOblivious(benchmark::State& state,
                    unsigned depth,
                    unsigned batch,
                    unsigned tree_count,
                    unsigned cuts,
                    bool strict_nan) {
  std::mt19937 rng(23);
  constexpr unsigned width = 28;
  std::vector<T> input(width * batch);
  for (auto& x : input) {
    x = rng() % cuts;
  }
  if (strict_nan) {
    for (size_t i = 0; i < input.size(); i += 31) {
      input[i] = std::numeric_limits<T>::quiet_NaN();
    }
  }
  std::vector<std::vector<ObliviousLevel<T>>> levels(tree_count);
  std::vector<double> values(1u << depth);
  for (unsigned i = 0; i < values.size(); ++i) {
    values[i] = i;
  }
  std::vector<ObliviousTree<T>> trees;
  std::vector<double> expected(batch), out(batch);
  for (auto& tree : levels) {
    for (unsigned i = 0; i < depth; ++i) {
      const unsigned feature = rng() % width;
      const unsigned cut = rng() % cuts;
      // Tie strictness to the cut so each threshold has just one predicate.
      tree.push_back(
          {feature, T(cut),
           strict_nan && (cut & 1) ? Comparison::Less : Comparison::LessEqual,
           strict_nan && (cut & 2) ? MissingDirection::Right
                                   : MissingDirection::Left});
    }
    trees.push_back({tree, values});
    for (unsigned r = 0; r < batch; ++r) {
      unsigned id = 0;
      for (auto it = tree.rbegin(); it != tree.rend(); ++it) {
        const T x = input[r * width + it->feature];
        const bool right =
            std::isnan(x) ? it->missing == MissingDirection::Right
            : it->comparison == Comparison::Less ? x >= it->threshold
                                                 : x > it->threshold;
        id = 2 * id + right;
      }
      expected[r] += values[id];
    }
  }
  const ObliviousForest<T> forest(trees);
  forest.predict(input, batch, width, out);
  if (out != expected) {
    state.SkipWithError("Incorrect oblivious predictions");
    return;
  }
  for (auto _ : state) {
    forest.predict(input, batch, width, out);
    benchmark::DoNotOptimize(out.data());
    benchmark::ClobberMemory();
  }
  state.SetItemsProcessed(state.iterations() * batch);
  state.counters["bytes"] = forest.size_bytes() + sizeof(forest);
}

const bool registered = [] {
  for (unsigned depth : {5, 6, 8}) {
    for (unsigned batch : {1, 256}) {
      const auto name = "oblivious/f32/" + std::to_string(depth) + "/" +
                        std::to_string(batch);
      benchmark::RegisterBenchmark(name.c_str(), ScoreOblivious<float>, depth,
                                   batch, 256u, 32u, false);
    }
  }
  for (unsigned depth : {6, 8}) {
    for (unsigned trees : {256, 1024}) {
      for (unsigned cuts : {32, 128}) {
        const auto suffix = std::to_string(depth) + "/" +
                            std::to_string(trees) + "/" + std::to_string(cuts);
        benchmark::RegisterBenchmark(("oblivious_bins/f32/" + suffix).c_str(),
                                     ScoreOblivious<float>, depth, 256u, trees,
                                     cuts, true);
        benchmark::RegisterBenchmark(("oblivious_bins/f64/" + suffix).c_str(),
                                     ScoreOblivious<double>, depth, 256u, trees,
                                     cuts, true);
      }
    }
  }
  RegisterSuite<float>();
  RegisterSuite<double>();
  RegisterWideDomain();
  return true;
}();

}  // namespace
}  // namespace pixie::decision_tree
