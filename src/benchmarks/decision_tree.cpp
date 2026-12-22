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
#include <tuple>
#include <type_traits>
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

template <class T, class Forest = DecisionForest<T>>
void Score(benchmark::State& state,
           const workloads::Profile& profile,
           unsigned batch,
           Accumulation mode,
           Domain domain) {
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
    Forest forest = [&] {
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
      if constexpr (std::is_same_v<Forest, detail::CompactForest<T>>) {
        return Forest(trees);
      } else {
        return Forest({.trees = trees, .feature_count = data.w});
      }
    }();
    const auto elapsed = std::chrono::steady_clock::now() - start;
    std::vector<double> out(data.n);
    auto score = [&] {
      for (unsigned i = first; i < data.n; i += batch) {
        unsigned n = std::min(batch, data.n - i);
        auto rows = std::span(data.rows).subspan(i * data.w, n * data.w);
        auto result = std::span(out).subspan(i, n);
        if constexpr (std::is_same_v<Forest, DecisionForest<T>>) {
          forest.predict(rows, n, data.w, result, mode);
        } else {
          forest.evaluate(rows, n, data.w, result, 1, false, false);
        }
      }
    };
    score();
    for (size_t i = first; i < data.n; ++i) {
      double expected = 0;
      long double precise = 0;
      for (size_t t = 0; t < values.size(); ++t) {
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
    const size_t evaluations = (data.n - first) * values.size();
    state.counters["shared_bytes"] = 0;
    state.counters["bytes"] = sizeof(Forest) + forest.size_bytes();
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
      benchmark::RegisterBenchmark((prefix + "public" + suffix).c_str(),
                                   Score<double>, profile, batch,
                                   Accumulation::Fast, domain);
      benchmark::RegisterBenchmark((prefix + "compact" + suffix).c_str(),
                                   Score<double, detail::CompactForest<double>>,
                                   profile, batch, Accumulation::Fast, domain);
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
    const std::string prefix =
        std::string("suite/") + p.name + (sizeof(T) == 4 ? "/f32/" : "/f64/");
    auto add = [&](const char* name, unsigned batch, Accumulation mode) {
      benchmark::RegisterBenchmark((prefix + name).c_str(), Score<T>, p, batch,
                                   mode, Domain::Ordinary);
    };
    add("forest/fast", 1024, Accumulation::Fast);
    add("forest/accurate", 1024, Accumulation::Accurate);
    add("forest/fast/1", 1, Accumulation::Fast);
    if (p.leaves <= 32) {
      add("forest/fast/100", 100, Accumulation::Fast);
    }
  }
}

const bool registered = [] {
  RegisterSuite<float>();
  RegisterSuite<double>();
  RegisterWideDomain();
  return true;
}();

}  // namespace
}  // namespace pixie::decision_tree
