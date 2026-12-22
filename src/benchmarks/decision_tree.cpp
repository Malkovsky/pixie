#include <benchmark/benchmark.h>

#include <algorithm>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <random>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <vector>

#include "decision_tree_workloads.h"
#include "pixie/decision_tree/implementations.h"

namespace pixie::decision_tree {
namespace {

enum class Schedule {
  Single,
  Scalar,
  Chunks,
  Compact,
  Tiles,
  Packed,
  Row,
  Major,
  Block,
  Masks,
  Sliced,
  Hybrid
};

template <class T>
void CompareBatch(benchmark::State& state,
                  Schedule schedule,
                  unsigned batch,
                  const std::vector<std::vector<T>>& rows,
                  const std::vector<std::vector<NumericSplit<T>>>& trees,
                  const std::vector<std::vector<uint32_t>>& expected) {
  const auto width = rows.front().size();
  std::vector<T> input;
  for (const auto& row : rows) {
    input.insert(input.end(), row.begin(), row.end());
  }
  std::vector<uint32_t> result(rows.size() * trees.size(), UINT32_MAX);
  auto measure = [&](size_t bytes, auto predict) {
    auto run = [&] {
      for (size_t i = 0; i < rows.size(); i += batch) {
        const auto n = std::min<size_t>(batch, rows.size() - i);
        predict(std::span<const T>(input).subspan(i * width, n * width), n,
                std::span(result).subspan(i * trees.size(), n * trees.size()));
      }
    };
    run();
    for (size_t i = 0; i < rows.size(); ++i) {
      if (!std::equal(expected[i].begin(), expected[i].end(),
                      result.begin() + i * trees.size())) {
        state.SkipWithError("Batch leaf mismatch");
        return;
      }
    }
    benchmark::DoNotOptimize(result.data());
    for (auto _ : state) {
      run();
      benchmark::ClobberMemory();
    }
    state.counters["model_bytes"] = bytes;
    state.SetItemsProcessed(state.iterations() * rows.size() * trees.size());
  };
  if (schedule == Schedule::Masks) {
    BatchForest<T> forest(trees);
    typename BatchForest<T>::Scratch scratch(width);
    measure(forest.size_bytes(), [&](auto x, size_t n, auto y) {
      forest.evaluate(x, n, width, y, scratch);
    });
    return;
  }
  auto tiled = [&]<class Tree>() {
    InterleavedForest<Tree> forest(trees);
    std::vector<T> scratch(width * 64);
    measure(forest.size_bytes(), [&](auto x, size_t n, auto y) {
      if (schedule == Schedule::Row) {
        for (size_t i = 0; i < n; ++i) {
          forest.template evaluate<4>(
              x.subspan(i * width, width),
              y.subspan(i * trees.size(), trees.size()));
        }
      } else if (schedule == Schedule::Major || schedule == Schedule::Block) {
        forest.blocked(x, n, width, y, schedule == Schedule::Major ? 1 : 4);
      } else {
        forest.sliced(x, n, width, y, scratch,
                      schedule == Schedule::Hybrid ? 8 : 0);
      }
    });
  };
  if (width > 256) {
    tiled.template operator()<PackedTree<T>>();
  } else {
    tiled.template operator()<TiledTree<T, sizeof(T) == 4 ? 96 : 160>>();
  }
}

template <class T>
void Compare(benchmark::State& state,
             Schedule schedule,
             unsigned param,
             const std::vector<std::vector<T>>& rows,
             const std::vector<std::vector<NumericSplit<T>>>& trees,
             const std::vector<std::vector<uint32_t>>& expected) {
  if (schedule >= Schedule::Row) {
    return CompareBatch(state, schedule, param, rows, trees, expected);
  }
  std::vector<uint32_t> out(trees.size());
  auto measure = [&](size_t bytes, auto predict) {
    for (size_t i = 0; i < rows.size(); ++i) {
      predict(rows[i]);
      if (out != expected[i]) {
        state.SkipWithError("Forest leaf ID mismatch");
        return;
      }
    }
    benchmark::DoNotOptimize(out.data());
    for (auto _ : state) {
      for (const auto& row : rows) {
        predict(row);
        benchmark::ClobberMemory();
      }
    }
    state.counters["model_bytes"] = bytes;
    state.SetItemsProcessed(state.iterations() * rows.size() * trees.size());
  };
  if (schedule == Schedule::Scalar) {
    std::vector<ScalarTree<T>> forest;
    forest.reserve(trees.size());
    size_t bytes = forest.capacity() * sizeof(ScalarTree<T>);
    for (const auto& splits : trees) {
      bytes += forest.emplace_back(splits).size_bytes();
    }
    measure(bytes, [&](const auto& row) {
      for (size_t i = 0; i < forest.size(); ++i) {
        out[i] = forest[i].evaluate(row);
      }
    });
  } else if (schedule == Schedule::Chunks || schedule == Schedule::Compact) {
    HorizontalForest<T> forest(trees);
    if (schedule == Schedule::Chunks) {
      measure(forest.size_bytes(),
              [&](const auto& row) { forest.chunks(row, out, param); });
    } else {
      typename HorizontalForest<T>::Scratch scratch(trees.size());
      measure(forest.size_bytes(), [&](const auto& row) {
        forest.compact(row, out, scratch, param);
      });
    }
  } else {
    auto tiled = [&]<class Tree>() {
      InterleavedForest<Tree> forest(trees);
      auto run = [&]<unsigned Group>() {
        measure(forest.size_bytes(), [&](const auto& row) {
          forest.template evaluate<Group>(row, out);
        });
      };
      if (param == 1) {
        run.template operator()<1>();
      }
      if (param == 4) {
        run.template operator()<4>();
      }
      if (param == 8) {
        run.template operator()<8>();
      }
    };
    if (schedule == Schedule::Packed) {
      tiled.template operator()<PackedTree<T>>();
    } else {
      tiled.template operator()<TiledTree<T, sizeof(T) == 4 ? 96 : 160>>();
    }
  }
}

template <typename T, typename Tree>
void Evaluate(benchmark::State& state,
              const std::string& path,
              Schedule schedule = Schedule::Single,
              unsigned param = 0,
              unsigned synthetic_width = 0) {
  std::ifstream input;
  size_t count = 1024, width = 10, trees = 1;
  if (!path.empty()) {
    input.open(path);
    if (!(input >> count >> width >> trees) || !count || !width || !trees) {
      state.SkipWithError("Cannot read prepared decision tree data");
      return;
    }
  }

  if (synthetic_width) {
    width = synthetic_width;
    trees = 100;
  }
  std::vector<std::vector<T>> rows(count, std::vector<T>(width));
  std::mt19937 rng(1214);
  std::vector<uint32_t> expected(count);
  if (synthetic_width) {
    for (auto& row : rows) {
      for (auto& x : row) {
        x = T(rng() & 1);
      }
    }
  } else if (path.empty()) {
    // Each level tests one bit, so the input bits spell the leaf ID.
    for (uint32_t i = 0; i < count; ++i) {
      expected[i] = i;
    }
    std::shuffle(expected.begin(), expected.end(), std::mt19937(42));
    for (size_t i = 0; i < count; ++i) {
      for (size_t j = 0; j < width; ++j) {
        rows[i][j] = (expected[i] >> j) & 1;
      }
    }
  } else {
    for (auto& row : rows) {
      for (auto& value : row) {
        input >> value;
      }
    }
  }

  std::vector<Tree> forest;
  forest.reserve(trees);
  size_t bytes = 0;
  std::vector<std::vector<NumericSplit<T>>> source;
  std::vector<std::vector<uint32_t>> reference;
  if (schedule != Schedule::Single) {
    reference.resize(count, std::vector<uint32_t>(trees));
  }
  for (size_t t = 0; t < trees; ++t) {
    size_t n = count - 1;
    if (!path.empty() && !(input >> n)) {
      state.SkipWithError("Missing tree");
      return;
    }
    if (synthetic_width) {
      n = 1 + rng() % 255;
    }
    std::vector<NumericSplit<T>> splits(n);
    if (synthetic_width) {
      // Grow random open edges instead of complete levels to force divergence.
      int32_t root = 0;
      std::vector<int32_t*> edges{&root};
      for (size_t i = 0; i < n; ++i) {
        auto& next = edges[rng() % edges.size()];
        *next = static_cast<int32_t>(i);
        auto& s = splits[i];
        s.feature = static_cast<uint32_t>(rng() % width);
        s.threshold = T{0.5};
        next = &s.left;
        edges.push_back(&s.right);
      }
      for (size_t i = 0; i < edges.size(); ++i) {
        *edges[i] = ~static_cast<int32_t>(i);
      }
      for (size_t i = 0; i < count; ++i) {
        auto node = root;
        while (node >= 0) {
          const auto& s = splits[node];
          node = rows[i][s.feature] > s.threshold ? s.right : s.left;
        }
        expected[i] = ~node;
      }
    } else if (path.empty()) {
      const auto child = [n](int32_t i) {
        return i < static_cast<int32_t>(n) ? i : ~(i - static_cast<int32_t>(n));
      };
      for (uint32_t i = 0; i < n; ++i) {
        const auto bit = static_cast<uint32_t>(width - std::bit_width(i + 1));
        splits[i] = {bit, T{0}, child(2 * i + 1), child(2 * i + 2)};
      }
    } else {
      for (auto& s : splits) {
        s.strict = true;
        input >> s.feature >> s.threshold >> s.left >> s.right >> s.nan_right;
      }
      for (auto& leaf : expected) {
        input >> leaf;
      }
      if (!input) {
        state.SkipWithError("Invalid prepared tree or leaf IDs");
        return;
      }
    }

    if (schedule != Schedule::Single) {
      source.push_back(std::move(splits));
      for (size_t i = 0; i < count; ++i) {
        reference[i][t] = expected[i];
      }
      continue;
    }
    std::vector<uint32_t> original(n + 1, UINT32_MAX);
    const auto& tree =
        forest.emplace_back(std::span<const NumericSplit<T>>(splits),
                            std::span<uint32_t>(original));
    bytes += tree.size_bytes();
    for (size_t i = 0; i < count; ++i) {
      const auto id = tree.evaluate(rows[i]);
      if (id >= original.size() || original[id] != expected[i]) {
        state.SkipWithError("Original leaf ID mismatch");
        return;
      }
    }
  }

  if (schedule != Schedule::Single) {
    return Compare(state, schedule, param, rows, source, reference);
  }
  for (auto _ : state) {
    uint64_t sum = 0;
    for (const auto& row : rows) {
      for (const auto& tree : forest) {
        sum += tree.evaluate(row);
      }
    }
    benchmark::DoNotOptimize(sum);
  }
  state.counters["model_bytes"] = bytes;
  state.counters["rows/s"] =
      benchmark::Counter(count, benchmark::Counter::kIsIterationInvariantRate);
  state.SetItemsProcessed(state.iterations() * count * trees);
}

template <typename T>
void Register(const std::string& prefix,
              const std::string& path,
              unsigned width = 0) {
  if (!path.empty() || width) {
    for (unsigned batch : {8u, 64u, 256u}) {
      auto register_batch = [&](const char* name, Schedule schedule) {
        benchmark::RegisterBenchmark(
            (prefix + "/batch/" + std::to_string(batch) + "/" + name).c_str(),
            Evaluate<T, ScalarTree<T>>, path, schedule, batch, width);
      };
      register_batch("row4", Schedule::Row);
      register_batch("major", Schedule::Major);
      register_batch("block4", Schedule::Block);
      register_batch("masks", Schedule::Masks);
      register_batch("sliced", Schedule::Sliced);
      register_batch("hybrid8", Schedule::Hybrid);
    }
    auto add = [&](std::string name, Schedule schedule, unsigned param = 0) {
      benchmark::RegisterBenchmark((prefix + "/forest/" + name).c_str(),
                                   Evaluate<T, ScalarTree<T>>, path, schedule,
                                   param, width);
    };
    add("scalar", Schedule::Scalar);
    for (unsigned tail : {0u, 2u}) {
      add("chunks" + std::to_string(tail), Schedule::Chunks, tail);
      add("compact" + std::to_string(tail), Schedule::Compact, tail);
    }
    for (unsigned group : {1u, 4u, 8u}) {
      if (width <= 256) {
        add("tiles" + std::to_string(group), Schedule::Tiles, group);
      }
      add("packed" + std::to_string(group), Schedule::Packed, group);
    }
    if (width) {
      return;
    }
  }
  benchmark::RegisterBenchmark((prefix + "/scalar").c_str(),
                               Evaluate<T, ScalarTree<T>>, path,
                               Schedule::Single, 0u, 0u);
  benchmark::RegisterBenchmark((prefix + "/tiled96").c_str(),
                               Evaluate<T, TiledTree<T, 96>>, path,
                               Schedule::Single, 0u, 0u);
  benchmark::RegisterBenchmark((prefix + "/tiled128").c_str(),
                               Evaluate<T, TiledTree<T, 128>>, path,
                               Schedule::Single, 0u, 0u);
  if constexpr (std::is_same_v<T, double>) {
    benchmark::RegisterBenchmark((prefix + "/tiled160").c_str(),
                                 Evaluate<T, TiledTree<T, 160>>, path,
                                 Schedule::Single, 0u, 0u);
  }
}

// PIXIE_CATEGORY_DATA: whitespace rows/width/tree count, then per tree its
// split count and (feature threshold left right category_count IDs...),
// then each input row followed by one reference leaf ID per tree.
template <class T>
struct MixedFixture {
  std::vector<std::vector<MixedSplit<T>>> trees;
  std::vector<T> rows;
  std::vector<uint32_t> expected;
  unsigned n = 0, w = 0;
  MixedFixture() = default;
  explicit MixedFixture(const std::string& path) {
    std::ifstream in(path);
    in.exceptions(std::ios::failbit | std::ios::badbit);
    unsigned count;
    in >> n >> w >> count;
    trees.resize(count);
    for (auto& tree : trees) {
      unsigned size;
      in >> size;
      tree.resize(size);
      for (auto& [s, set] : tree) {
        double threshold;
        unsigned k;
        in >> s.feature >> threshold >> s.left >> s.right >> k;
        // Round down to preserve <= on float inputs.
        s.threshold = threshold;
        if (s.threshold > threshold) {
          s.threshold =
              std::nextafter(s.threshold, -std::numeric_limits<T>::infinity());
        }
        set.resize(k);
        for (auto& id : set) {
          in >> id;
        }
      }
    }
    for (unsigned i = 0; i < n; ++i) {
      for (unsigned j = 0; j < w; ++j) {
        std::string x;
        in >> x;
        rows.push_back(std::stod(x));
      }
      for (unsigned j = 0; j < count; ++j) {
        in >> expected.emplace_back();
      }
    }
  }
  template <class Predict>
  void measure(benchmark::State& state, Predict predict) const {
    std::vector<uint32_t> out(expected.size());
    auto run = [&] {
      for (unsigned i = 0; i < n; ++i) {
        predict(std::span(rows).subspan(i * w, w),
                std::span(out).subspan(i * trees.size(), trees.size()));
      }
      benchmark::ClobberMemory();
    };
    run();
    if (out != expected) {
      state.SkipWithError("Incorrect categorical leaf");
      return;
    }
    for (auto _ : state) {
      run();
    }
    state.counters["time/tree"] = benchmark::Counter(
        expected.size(), benchmark::Counter::kIsIterationInvariantRate |
                             benchmark::Counter::kInvert);
    state.SetItemsProcessed(state.iterations() * expected.size());
  }
};

template <class T, unsigned Bits>
void MixedRun(benchmark::State& state,
              std::string path,
              unsigned group,
              unsigned block) {
  try {
    MixedFixture<T> data(path);
    std::vector<CategoricalForest<T, Bits>> forests;
    auto trees = std::span(data.trees);
    unsigned expanded = 0;
    size_t bytes = 0;
    while (!trees.empty()) {
      auto part = trees.first(std::min<size_t>(trees.size(), block));
      auto& f = forests.emplace_back(part);
      expanded = std::max(expanded, f.expanded_width());
      bytes += f.size_bytes();
      trees = trees.subspan(part.size());
    }
    state.counters["expanded"] = expanded;
    state.counters["bytes"] = bytes;
    data.measure(state, [&](auto row, auto remaining) {
      for (auto& forest : forests) {
        auto out = remaining.first(std::min<size_t>(block, remaining.size()));
        remaining = remaining.subspan(out.size());
        if (group == 1) {
          forest.template evaluate<1>(row, out);
        } else if (group == 4) {
          forest.template evaluate<4>(row, out);
        } else {
          forest.template evaluate<8>(row, out);
        }
      }
    });
  } catch (const std::exception& e) {
    state.SkipWithError(e.what());
  }
}

template <class T>
void DirectRun(benchmark::State& state, std::string path) {
  MixedFixture<T> data(path);
  struct Node {
    NumericSplit<T> s;
    unsigned begin, end;
  };
  std::vector<std::vector<Node>> trees;
  std::vector<uint32_t> words;
  for (auto& tree : data.trees) {
    auto& nodes = trees.emplace_back();
    for (auto& [s, set] : tree) {
      unsigned begin = words.size();
      for (auto id : set) {
        const auto j = begin + id / 32;
        if (words.size() <= j) {
          words.resize(j + 1);
        }
        words[j] |= 1u << (id % 32);
      }
      nodes.push_back({s, begin, unsigned(words.size())});
    }
  }
  data.measure(state, [&](auto row, auto out) {
    for (size_t i = 0; i < trees.size(); ++i) {
      int j = trees[i].empty() ? -1 : 0;
      while (j >= 0) {
        const auto& [s, a, b] = trees[i][j];
        T x = row[s.feature];
        bool left;
        if (a == b) {
          left = !(x > s.threshold);
        } else {
          unsigned id = x > -1 && x < 65536 ? unsigned(x) : 65536;
          left = id / 32 < b - a && ((words[a + id / 32] >> (id % 32)) & 1);
        }
        j = left ? s.left : s.right;
      }
      out[i] = ~j;
    }
  });
}

// Pack answers once per row across the whole forest. Only the lookup tables,
// trees and local-order payloads survive construction.
template <class Tree>
struct AnswerScorer {
  struct Table {
    unsigned source, begin, count, extent;
    std::vector<uint64_t> words;
  };
  struct Entry {
    Tree tree;
    size_t base;
  };
  std::vector<Table> tables;
  std::vector<Entry> entries;
  std::vector<double> payload;
  unsigned width;

  AnswerScorer(const MixedFixture<double>& data,
               const std::vector<std::vector<double>>& values)
      : width(data.w) {
    if (width > 256) {
      throw std::length_error("Too many source columns");
    }
    struct Predicate {
      unsigned column;
      uint64_t mask;
    };
    std::vector<std::map<std::vector<uint32_t>, Predicate>> groups(width);
    for (const auto& tree : data.trees) {
      for (const auto& [s, set] : tree) {
        if (!set.empty()) {
          groups.at(s.feature).try_emplace(set);
        }
      }
    }
    for (unsigned f = 0; f < data.w; ++f) {
      auto& group = groups[f];
      if (group.empty()) {
        continue;
      }
      unsigned extent = 0;
      for (const auto& [set, predicate] : group) {
        auto last = std::ranges::max(set);
        if (last >= 65536) {
          throw std::length_error("Category outside fixture domain");
        }
        extent = std::max(extent, last + 1);
      }
      const unsigned count = extent <= 64 ? 1 : (group.size() + 63) / 64;
      if (count > 256 - width) {
        throw std::length_error("Too many answer columns");
      }
      auto& table = tables.emplace_back(f, width, count, extent);
      // Last row is all zeros for unknown categories. Small domains use
      // one-hot categories; larger ones store 64 predicate answers per word.
      table.words.resize((extent + 1) * count);
      unsigned bit = 0;
      for (auto& [set, p] : group) {
        if (extent <= 64) {
          p = {width, 0};
          for (auto id : set) {
            table.words[id] = uint64_t{1} << id;
            p.mask |= table.words[id];
          }
        } else {
          p = {width + bit / 64, uint64_t{1} << (bit % 64)};
          for (auto id : set) {
            table.words[id * count + bit / 64] |= p.mask;
          }
          ++bit;
        }
      }
      width += count;
    }

    entries.reserve(data.trees.size());
    for (size_t t = 0; t < data.trees.size(); ++t) {
      const auto& source = data.trees[t];
      std::vector<NumericSplit<double>> splits;
      std::vector<uint8_t> flags;
      for (const auto& [s, set] : source) {
        auto& split = splits.emplace_back(s);
        flags.push_back(!set.empty());
        if (!set.empty()) {
          const auto p = groups[s.feature].at(set);
          split.feature = p.column;
          split.threshold = std::bit_cast<double>(p.mask);
        }
      }
      // Each split receives the sum of its descendant leaf frequencies.
      std::vector<uint32_t> leaves(source.size() + 1), weights(source.size());
      for (size_t i = 0; i < data.n / 2; ++i) {
        ++leaves.at(data.expected[i * data.trees.size() + t]);
      }
      auto visits = [&](auto& self, int node) -> uint32_t {
        if (node < 0) {
          return leaves.at(~node);
        }
        const auto& s = splits.at(node);
        return weights[node] = self(self, s.left) + self(self, s.right);
      };
      if (!splits.empty()) {
        visits(visits, 0);
      }
      entries.push_back({Tree(splits, leaves, weights, flags), payload.size()});
      for (auto id : leaves) {
        payload.push_back(values[t].at(id));
      }
    }
    payload.shrink_to_fit();
  }

  double evaluate(std::span<const double> row) const {
    alignas(64) double prepared[256];
    std::ranges::copy(row, prepared);
    for (const auto& table : tables) {
      const double x = row[table.source];
      const unsigned id =
          x > -1 && x < table.extent ? unsigned(x) : table.extent;
      std::memcpy(prepared + table.begin, table.words.data() + id * table.count,
                  table.count * sizeof(double));
    }
    double sum = 0;
    for (const auto& [tree, base] : entries) {
      sum += payload[base + tree.evaluate({prepared, width})];
    }
    return sum;
  }

  size_t answer_bytes() const {
    size_t bytes = tables.capacity() * sizeof(Table);
    for (const auto& table : tables) {
      bytes += table.words.capacity() * sizeof(uint64_t);
    }
    return bytes;
  }

  size_t size_bytes() const {
    size_t bytes = answer_bytes() + entries.capacity() * sizeof(Entry) +
                   payload.capacity() * sizeof(double);
    for (const auto& entry : entries) {
      bytes += entry.tree.size_bytes();
    }
    return bytes;
  }

  static size_t shared_bytes() { return Tree::shared_bytes(); }
};

template <class T>
MixedFixture<T> SyntheticTrees(bool skew, unsigned leaves);

template <class T>
MixedFixture<T> ScoreFixture(const std::string& path,
                             unsigned leaves,
                             bool coherent) {
  if (!leaves) {
    return MixedFixture<T>(path);
  }
  auto data = SyntheticTrees<T>(true, leaves);
  if (coherent) {
    // Expand in source order so the held-out boundary stays between groups.
    std::vector<T> rows(data.rows.size() * 32);
    for (size_t i = 0; i < data.n * 32; ++i) {
      std::copy_n(data.rows.data() + (i / 32) * data.w, data.w,
                  rows.data() + i * data.w);
    }
    data.rows.swap(rows);
    data.n *= 32;
  }
  // Recover original leaf IDs directly from the numeric source trees.
  data.expected.reserve(data.n * data.trees.size());
  for (size_t i = 0; i < data.n; ++i) {
    for (const auto& tree : data.trees) {
      int node = 0;
      while (node >= 0) {
        const auto& s = tree[node].split;
        node =
            data.rows[i * data.w + s.feature] > s.threshold ? s.right : s.left;
      }
      data.expected.push_back(~node);
    }
  }
  return data;
}

enum class ScoreMode { Raw, Prepare, Prepared, Inclusive };

// Compute reference IDs independently of the encoders. Statistics describe
// only held-out rows. leaves32 measures divergence, not the number of tiles.
template <class T>
MixedFixture<T> Workload(benchmark::State& state, const workloads::Profile& p) {
  MixedFixture<T> data;
  workloads::Generate<T>(p, data);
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

struct ScoreOptions {
  unsigned leaves = 0;
  bool coherent = false;
  unsigned cutoff = 0;
  Strategy strategy = Strategy::Auto;
  bool profile = false;
  const workloads::Profile* workload = nullptr;
  Accumulation accumulation = Accumulation::Fast;
};

template <class Forest,
          class T,
          bool HeldOut = false,
          ScoreMode Mode = ScoreMode::Raw,
          unsigned Trees = 1,
          unsigned Samples = 1,
          bool AcrossSamples = false>
void ScoreMixed(benchmark::State& state,
                std::string path,
                unsigned batch,
                ScoreOptions options) {
  try {
    auto data = options.workload
                    ? Workload<T>(state, *options.workload)
                    : ScoreFixture<T>(path, options.leaves, options.coherent);
    // The fixture supplies original leaf IDs, not trained scores. Assign
    // deterministic payloads so both schedules include the same reduction.
    std::vector<std::vector<double>> values(data.trees.size());
    std::mt19937 rng(481);
    for (size_t t = 0; t < values.size(); ++t) {
      values[t].resize(data.trees[t].size() + 1);
      for (double& value : values[t]) {
        value = double(rng()) / 1234567.;
      }
    }
    const unsigned first = HeldOut ? data.n / 2 : 0;
    if (HeldOut && (!first || data.n % 2 || data.trees.empty())) {
      throw std::invalid_argument("Expected two equal nonempty samples");
    }
    const auto start = std::chrono::steady_clock::now();
    Forest forest = [&] {
      if constexpr (std::is_same_v<Forest, DecisionForest<T>>) {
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
        return Forest(trees, {.feature_count = data.w});
      } else if constexpr (std::is_same_v<Forest, InferenceEngine<T>>) {
        if (options.profile) {
          auto profile = std::span(data.rows).first(size_t(first) * data.w);
          return Forest(data.trees, values, options.strategy, profile, data.w);
        }
        return Forest(data.trees, values, options.strategy);
      } else if constexpr (requires { Forest(data, values); }) {
        return Forest(data, values);
      } else {
        return Forest(data.trees, values);
      }
    }();
    const auto elapsed = std::chrono::steady_clock::now() - start;
    std::vector<double> out(data.n);
    std::vector<uint16_t> bins;
    std::vector<uint16_t> scratch;
    if constexpr (AcrossSamples) {
      scratch.resize(32 * forest.bin_count());
    }
    auto scores = std::span(out).subspan(first);
    auto prepare = [&] {
      if constexpr (Mode != ScoreMode::Raw) {
        auto rows = std::span(data.rows).subspan(size_t(first) * data.w);
        forest.prepare(rows, scores.size(), data.w, bins);
      }
    };
    auto score = [&] {
      if constexpr (AcrossSamples) {
        forest.score_samples(bins, scores, scratch, options.cutoff);
      } else if constexpr (Mode != ScoreMode::Raw) {
        forest.template score<Trees, Samples>(bins, scores);
      } else {
        for (unsigned i = first; i < data.n; i += batch) {
          unsigned n = std::min(batch, data.n - i);
          auto rows = std::span(data.rows).subspan(i * data.w, n * data.w);
          auto result = std::span(out).subspan(i, n);
          if constexpr (std::is_same_v<Forest, DecisionForest<T>>) {
            forest.predict(rows, n, data.w, result, {options.accumulation});
          } else if constexpr (requires {
                                 forest.evaluate(rows, n, data.w, result);
                               }) {
            forest.evaluate(rows, n, data.w, result);
          } else {
            for (unsigned j = 0; j < n; ++j) {
              result[j] = forest.evaluate(rows.subspan(j * data.w, data.w));
            }
          }
        }
      }
    };
    if constexpr (Mode != ScoreMode::Raw) {
      state.counters["row_bytes"] = forest.bin_count() * sizeof(uint16_t);
      bins.resize(scores.size() * forest.bin_count());
      prepare();
    }
    score();
    for (size_t i = first; i < data.n; ++i) {
      double expected = 0;
      long double precise = 0;
      for (size_t t = 0; t < values.size(); ++t) {
        const auto value = values[t].at(data.expected[i * values.size() + t]);
        expected += value;
        precise += value;
      }
      if (options.accumulation == Accumulation::Accurate
              ? !(std::abs(out[i] - precise) <=
                  4 * std::numeric_limits<double>::epsilon() * precise)
              : out[i] != expected) {
        state.SkipWithError("Incorrect forest sum");
        return;
      }
    }
    for (auto _ : state) {
      if constexpr (Mode == ScoreMode::Prepare ||
                    Mode == ScoreMode::Inclusive) {
        prepare();
      }
      if constexpr (Mode != ScoreMode::Prepare) {
        score();
      }
      benchmark::ClobberMemory();
    }
    const size_t evaluations = (data.n - first) * values.size();
    if constexpr (HeldOut) {
      size_t shared = 0;
      if constexpr (requires { forest.answer_bytes(); }) {
        shared = Forest::shared_bytes();
        state.counters["answer_bytes"] = forest.answer_bytes();
        state.counters["payload_bytes"] =
            forest.payload.capacity() * sizeof(double);
        state.counters["expanded"] = forest.width;
      }
      state.counters["shared_bytes"] = shared;
      state.counters["bytes"] = sizeof(Forest) + forest.size_bytes() + shared;
      state.counters["build_ns"] =
          std::chrono::duration<double, std::nano>(elapsed).count();
      state.counters["time/row"] = benchmark::Counter(
          data.n - first, benchmark::Counter::kIsIterationInvariantRate |
                              benchmark::Counter::kInvert);
    } else {
      state.counters["bytes"] = forest.size_bytes();
    }
    state.counters["time/tree"] = benchmark::Counter(
        evaluations, benchmark::Counter::kIsIterationInvariantRate |
                         benchmark::Counter::kInvert);
    state.SetItemsProcessed(state.iterations() * evaluations);
  } catch (const std::exception& e) {
    state.SkipWithError(e.what());
  }
}

template <class T>
void RegisterSuite() {
  for (const auto& p : workloads::profiles) {
    const std::string prefix =
        std::string("suite/") + p.name + (sizeof(T) == 4 ? "/f32/" : "/f64/");
    auto add = [&]<class Forest>(const char* name, unsigned batch,
                                 bool profile = false) {
      auto key = prefix + name + "/" + std::to_string(batch);
      benchmark::RegisterBenchmark(
          key.c_str(), ScoreMixed<Forest, T, true>, std::string{}, batch,
          ScoreOptions{.profile = profile, .workload = &p});
    };
    using Engine = InferenceEngine<T>;
    if (p.leaves == 31 || p.leaves == 255) {
      for (auto mode : {Accumulation::Fast, Accumulation::Accurate}) {
        const auto key =
            prefix +
            (mode == Accumulation::Fast ? "forest/fast" : "forest/accurate");
        benchmark::RegisterBenchmark(
            key.c_str(), ScoreMixed<DecisionForest<T>, T, true>, std::string{},
            1024u, ScoreOptions{.workload = &p, .accumulation = mode});
      }
    }
    add.template operator()<Engine>("auto", 1);
    add.template operator()<Engine>("auto", 1024);
    if (p.leaves <= 32) {
      add.template operator()<Engine>("auto", 100);
      add.template operator()<BottomUpForest<T>>("bottom", 1024);
      if constexpr (std::is_same_v<T, double>) {
        add.template operator()<PathMaskForest>("path", 1);
      }
    }
    if (p.leaves == 63) {
      add.template operator()<Engine>("profiled", 1024, true);
    }
  }
}

void RegisterMicrokernels(const std::string& model,
                          const std::string& path,
                          unsigned leaves = 0) {
  auto packed = [&]<class F>(const char* name) {
    benchmark::RegisterBenchmark(("packed_tile/" + model + "/" + name).c_str(),
                                 ScoreMixed<F, double, true>, path, 1024u,
                                 ScoreOptions{leaves});
  };
  packed.operator()<PackedPathForest>("path");
  packed.operator()<PackedBottomForest<double>>("bottom");
  if (leaves <= 32) {
    packed.operator()<PathMaskForest>("reference_path");
    packed.operator()<BottomUpForest<double>>("reference_bottom");
  }
  auto compare = [&]<unsigned K>() {
    const auto prefix = "microkernel/" + model + "/" + std::to_string(K) + "/";
    auto add = [&]<MicroKernel Kernel>(const char* name) {
      using Forest = CohortForest<double, K, Kernel>;
      benchmark::RegisterBenchmark((prefix + name).c_str(),
                                   ScoreMixed<Forest, double, true>, path,
                                   1024u, ScoreOptions{leaves});
    };
    add.template operator()<MicroKernel::TopDown>("top");
    add.template operator()<MicroKernel::BottomUp>("bottom");
    add.template operator()<MicroKernel::PathMask>("path");
  };
  compare.operator()<7>();
  compare.operator()<15>();
  compare.operator()<31>();
}

void RegisterEngine(const std::string& model,
                    const std::string& path,
                    unsigned leaves = 0) {
  const auto prefix = "engine/" + model + "/f64/";
  auto add = [&](std::string name, Strategy strategy, unsigned batch = 1024,
                 bool profile = false) {
    const auto key =
        prefix + name + (profile ? "/profile/" : "/") + std::to_string(batch);
    benchmark::RegisterBenchmark(
        key.c_str(), ScoreMixed<InferenceEngine<double>, double, true>, path,
        batch,
        ScoreOptions{
            .leaves = leaves, .strategy = strategy, .profile = profile});
  };
  add("auto", Strategy::Auto, 1);
  add("auto", Strategy::Auto);
  if (!leaves) {
    add("path", Strategy::Path, 1);
    add("bottom", Strategy::BottomUp);
  }
  for (bool profile : {false, true}) {
    add("cohort7", Strategy::Cohort7, 1024, profile);
    add("cohort15", Strategy::Cohort15, 1024, profile);
  }
}

void RegisterBinned(const std::string& model,
                    const std::string& path,
                    unsigned leaves = 0) {
  const auto prefix = "binned/" + model + "/f64/";
  auto add = [&](std::string name, auto run, unsigned batch = 1) {
    benchmark::RegisterBenchmark((prefix + name).c_str(), run, path, batch,
                                 ScoreOptions{leaves});
  };
  if (!leaves) {
    add("path", ScoreMixed<PathMaskForest, double, true>);
    add("bottom/1024", ScoreMixed<BottomUpForest<double>, double, true>, 1024);
  }
  auto compare = [&]<unsigned K>() {
    using Raw = AnswerScorer<IrregularTree<double, K>>;
    using Forest = BinnedForest<double, K>;
    const auto key = "k" + std::to_string(K) + "/";
    add(key + "raw", ScoreMixed<Raw, double, true>);
    add(key + "prepare", ScoreMixed<Forest, double, true, ScoreMode::Prepare>);
    auto schedule = [&]<unsigned Trees, unsigned Samples>() {
      const auto suffix = std::to_string(Trees) + "x" + std::to_string(Samples);
      add(key + "prepared/" + suffix,
          ScoreMixed<Forest, double, true, ScoreMode::Prepared, Trees,
                     Samples>);
      add(key + "inclusive/" + suffix,
          ScoreMixed<Forest, double, true, ScoreMode::Inclusive, Trees,
                     Samples>);
    };
    schedule.template operator()<1, 1>();
    schedule.template operator()<4, 1>();
    schedule.template operator()<1, 8>();
    schedule.template operator()<4, 4>();
  };
  compare.operator()<7>();
  compare.operator()<15>();
}

void RegisterSamples(const std::string& model,
                     const std::string& path,
                     unsigned leaves = 0,
                     bool coherent = false) {
  auto compare = [&]<unsigned K, ScoreMode Mode>() {
    using Forest = BinnedForest<double, K>;
    const auto prefix =
        "samples/" + model + "/f64/k" + std::to_string(K) +
        (Mode == ScoreMode::Prepared ? "/prepared/" : "/inclusive/");
    auto add = [&](std::string name, auto run, unsigned cutoff = 0) {
      benchmark::RegisterBenchmark((prefix + name).c_str(), run, path, 1u,
                                   ScoreOptions{leaves, coherent, cutoff});
    };
    add("1x8", ScoreMixed<Forest, double, true, Mode, 1, 8>);
    add("4x4", ScoreMixed<Forest, double, true, Mode, 4, 4>);
    for (unsigned cutoff : {0u, 4u, 12u}) {
      add("cutoff" + std::to_string(cutoff),
          ScoreMixed<Forest, double, true, Mode, 1, 1, true>, cutoff);
    }
  };
  compare.operator()<7, ScoreMode::Prepared>();
  compare.operator()<7, ScoreMode::Inclusive>();
  compare.operator()<15, ScoreMode::Prepared>();
  compare.operator()<15, ScoreMode::Inclusive>();
}

void RegisterIrregularScore(const std::string& model, const std::string& path) {
  const auto prefix = "irregular_score/" + model + "/f64/";
  auto add = [&]<class Forest>(std::string name, unsigned batch = 1) {
    benchmark::RegisterBenchmark((prefix + name).c_str(),
                                 ScoreMixed<Forest, double, true>, path, batch,
                                 ScoreOptions{});
  };
  add.operator()<PathMaskForest>("path");
  for (unsigned n : {1u, 256u, 1024u}) {
    add.operator()<BottomUpForest<double>>("bottom/" + std::to_string(n), n);
  }
  add.operator()<AnswerScorer<IrregularTree<double, 7>>>("k7/compact");
  add.operator()<AnswerScorer<IrregularTree<double, 7, true>>>("k7/expanded");
  add.operator()<AnswerScorer<IrregularTree<double, 7, false, true>>>(
      "k7/shared");
  add.operator()<AnswerScorer<IrregularTree<double, 15>>>("k15/compact");
  add.operator()<AnswerScorer<IrregularTree<double, 15, true>>>("k15/expanded");
}

template <class T>
void RegisterMixed(std::string name, std::string path) {
  if constexpr (std::is_same_v<T, double>) {
    benchmark::RegisterBenchmark((name + "/score/path").c_str(),
                                 ScoreMixed<PathMaskForest, T>, path, 1u,
                                 ScoreOptions{});
  }
  for (unsigned n : {1u, 8u, 16u, 32u, 33u, 64u, 65u, 100u, 128u, 129u, 255u,
                     256u, 257u, 512u, 2048u}) {
    benchmark::RegisterBenchmark(
        (name + "/score/bottom/" + std::to_string(n)).c_str(),
        ScoreMixed<BottomUpForest<T>, T>, path, n, ScoreOptions{});
  }
  benchmark::RegisterBenchmark((name + "/direct").c_str(), DirectRun<T>, path);
  for (unsigned g : {1u, 4u, 8u}) {
    auto suffix = "/" + std::to_string(g);
    benchmark::RegisterBenchmark((name + "/answers" + suffix).c_str(),
                                 MixedRun<T, 0>, path, g, UINT32_MAX);
    const bool airline = name.starts_with("mixed/airline/");
    if (!airline || sizeof(T) == 8) {
      benchmark::RegisterBenchmark((name + "/base" + suffix).c_str(),
                                   MixedRun<T, sizeof(T) * 8 - 8>, path, g,
                                   UINT32_MAX);
    }
    if (!airline) {
      benchmark::RegisterBenchmark((name + "/zero" + suffix).c_str(),
                                   MixedRun<T, sizeof(T) * 8>, path, g,
                                   UINT32_MAX);
    }
    if (airline && g == 4) {
      for (unsigned b : {4u, 6u, 8u, 16u, 32u, 50u, 64u}) {
        benchmark::RegisterBenchmark(
            (name + "/answers-block/" + std::to_string(b)).c_str(),
            MixedRun<T, 0>, path, g, b);
        if constexpr (sizeof(T) == 8) {
          benchmark::RegisterBenchmark(
              (name + "/base-block/" + std::to_string(b)).c_str(),
              MixedRun<T, 56>, path, g, b);
        }
        if (b <= 8) {
          benchmark::RegisterBenchmark(
              (name + "/zero-block/" + std::to_string(b)).c_str(),
              MixedRun<T, sizeof(T) * 8>, path, g, b);
        }
      }
    }
  }
}

// NumericSplit leaf intervals in half or roughly 1:7. A fresh feature at each
// depth gives independent decisions, with traffic proportional to leaf count.
template <class T>
MixedFixture<T> SyntheticTrees(bool skew, unsigned leaves) {
  MixedFixture<T> data;
  data.n = 2048;
  data.w = 64;
  std::mt19937 rng(481);
  data.rows.resize(data.n * data.w);
  for (auto& x : data.rows) {
    x = T(rng() >> 8) / 16777216;
  }
  data.trees.resize(32);
  for (auto& tree : data.trees) {
    unsigned offset = rng() % data.w;
    auto build = [&](auto& self, int first, int count, unsigned depth) -> int {
      if (count == 1) {
        return ~first;
      }
      const int node = tree.size();
      tree.emplace_back();
      const int left = skew ? (count + 7) / 8 : count / 2;
      tree[node].split = {(offset + depth) % data.w, T(left) / count,
                          self(self, first, left, depth + 1),
                          self(self, first + left, count - left, depth + 1)};
      return node;
    };
    build(build, 0, leaves, 0);
  }
  return data;
}

template <class T>
struct PreparedTrees {
  struct Input {
    std::vector<NumericSplit<T>> splits;
    std::vector<uint32_t> weights, ids;
    size_t offset;
  };
  std::vector<Input> trees;
  std::vector<T> rows;
  size_t width = 0;

  explicit PreparedTrees(const MixedFixture<T>& data) {
    // Start a new byte-indexed block only when the predicates won't fit.
    std::vector<const MixedSplit<T>*> columns;
    size_t offset = 0;
    for (const auto& source : data.trees) {
      auto& input = trees.emplace_back();
      const auto predicates = std::ranges::count_if(
          source, [](const auto& node) { return !node.categories.empty(); });
      if (columns.empty() || columns.size() - offset + predicates > 256) {
        offset = columns.size();
        columns.resize(columns.size() + data.w);
      }
      input.offset = offset;
      for (const auto& node : source) {
        auto& s = input.splits.emplace_back(node.split);
        if (s.feature >= data.w) {
          throw std::invalid_argument("Missing fixture feature");
        }
        if (!node.categories.empty()) {
          s.feature = columns.size() - input.offset;
          s.threshold = T{0.5};
          columns.push_back(&node);
        }
      }
      if (columns.size() - offset > 256) {
        throw std::length_error("Too many prepared features");
      }
      input.ids.resize(source.size() + 1);
      input.weights.resize(source.size());
    }
    width = columns.size();
    rows.reserve(data.n * width);
    for (size_t i = 0; i < data.n; ++i) {
      auto row = std::span(data.rows).subspan(i * data.w, data.w);
      unsigned feature = 0;
      for (auto* node : columns) {
        if (!node) {
          rows.push_back(row[feature++ % data.w]);
          continue;
        }
        const T x = row[node->split.feature];
        const unsigned id = x > -1 && x < 65536 ? unsigned(x) : 65536;
        const auto& set = node->categories;
        rows.push_back(std::ranges::find(set, id) == set.end());
      }
    }
  }

  std::span<const T> row(size_t i, size_t t) const {
    return std::span(rows).subspan(i * width + trees[t].offset,
                                   width - trees[t].offset);
  }

  // Fixture and synthetic numeric nodes both use <= with NaNs going left.
  uint32_t trace(size_t i, size_t t, bool profile, unsigned& depth) {
    auto& input = trees[t];
    auto values = row(i, t);
    int node = input.splits.empty() ? -1 : 0;
    depth = 0;
    while (node >= 0) {
      if (++depth > input.splits.size()) {
        throw std::invalid_argument("Cycle in fixture");
      }
      const auto& s = input.splits.at(node);
      if (profile) {
        ++input.weights[node];
      }
      node = values[s.feature] > s.threshold ? s.right : s.left;
    }
    return ~node;
  }
};

template <class T, class Tree>
void IrregularRun(benchmark::State& state,
                  std::string source,
                  bool weighted,
                  unsigned leaves,
                  bool shift,
                  bool smooth) {
  try {
    auto data =
        source == "balanced" || source == "skew"
            ? SyntheticTrees<T>(source == "skew", leaves ? leaves : 1024)
            : MixedFixture<T>(source);
    if (leaves) {
      // Keep held-out values fixed. Profile either the same right-heavy
      // distribution or its reflection, which favors the shallow branches.
      for (size_t i = 0; i < data.rows.size(); ++i) {
        auto& x = data.rows[i];
        x = shift && i < data.rows.size() / 2 ? x * x : 1 - x * x;
      }
    }
    PreparedTrees<T> prepared(data);
    const size_t half = data.n / 2;
    const size_t count = data.trees.size();
    if (!half || data.n % 2 || !count) {
      throw std::invalid_argument("Expected two equal nonempty samples");
    }
    for (size_t i = 0; i < half; ++i) {
      for (size_t t = 0; t < count; ++t) {
        unsigned depth;
        const auto id = prepared.trace(i, t, true, depth);
        if (!data.expected.empty() && id != data.expected[i * count + t]) {
          throw std::runtime_error("Incorrect profile leaf");
        }
      }
    }

    if (smooth) {
      // Synthetic nodes are in preorder. Add one profile's worth of
      // pseudocounts spread uniformly across the leaves, without rounding.
      for (auto& input : prepared.trees) {
        std::vector<uint32_t> below(input.splits.size());
        auto mass = [&](int32_t child) {
          return child < 0 ? 1u : below[child];
        };
        for (size_t i = below.size(); i-- > 0;) {
          const auto& s = input.splits[i];
          below[i] = mass(s.left) + mass(s.right);
          input.weights[i] = input.weights[i] * leaves + below[i] * half;
        }
      }
    }
    constexpr bool irregular =
        requires(const Tree& tree) { tree.tile_count(); };
    std::vector<Tree> forest;
    forest.reserve(count);
    const auto start = std::chrono::steady_clock::now();
    for (auto& input : prepared.trees) {
      if constexpr (irregular) {
        forest.emplace_back(input.splits, input.ids,
                            weighted ? std::span<const uint32_t>(input.weights)
                                     : std::span<const uint32_t>());
      } else {
        forest.emplace_back(input.splits, input.ids);
      }
    }
    const auto elapsed = std::chrono::steady_clock::now() - start;
    size_t bytes = 0, tiles = 0, visits = 0;
    for (const auto& tree : forest) {
      bytes += tree.size_bytes();
      if constexpr (irregular) {
        tiles += tree.tile_count();
      }
    }
    for (size_t i = half; i < data.n; ++i) {
      for (size_t t = 0; t < count; ++t) {
        unsigned depth;
        const auto expected = prepared.trace(i, t, false, depth);
        const auto row = prepared.row(i, t);
        const auto local = forest[t].evaluate(row);
        if (prepared.trees[t].ids.at(local) != expected ||
            (!data.expected.empty() &&
             expected != data.expected[i * count + t])) {
          throw std::runtime_error("Incorrect held-out original leaf");
        }
        if constexpr (irregular) {
          visits += forest[t].visits(row);
        } else if constexpr (std::is_same_v<Tree, ScalarTree<T>>) {
          visits += depth;
        } else {
          // Fixed tiles consume four levels except the 96-byte double tile.
          constexpr unsigned levels =
              std::is_same_v<Tree, TiledTree<double, 96>> ? 3 : 4;
          visits += (depth + levels - 1) / levels;
        }
      }
    }
    for (auto _ : state) {
      uint64_t sum = 0;
      for (size_t i = half; i < data.n; ++i) {
        for (size_t t = 0; t < count; ++t) {
          sum += forest[t].evaluate(prepared.row(i, t));
        }
      }
      benchmark::DoNotOptimize(sum);
    }
    const size_t evaluations = half * count;
    state.counters["bytes"] = bytes;
    state.counters["row_bytes"] = prepared.width * sizeof(T);
    state.counters["build_ns"] =
        std::chrono::duration<double, std::nano>(elapsed).count();
    state.counters["visits"] = double(visits) / evaluations;
    if constexpr (irregular) {
      state.counters["tiles"] = tiles;
      state.counters["shared_bytes"] = Tree::shared_bytes();
    }
    state.counters["time/tree"] = benchmark::Counter(
        evaluations, benchmark::Counter::kIsIterationInvariantRate |
                         benchmark::Counter::kInvert);
    state.SetItemsProcessed(state.iterations() * evaluations);
  } catch (const std::exception& e) {
    state.SkipWithError(e.what());
  }
}

template <class T>
void RegisterIrregular(std::string model, std::string source) {
  const auto prefix =
      "irregular/" + model + (sizeof(T) == 4 ? "/f32/" : "/f64/");
  auto add = [&](std::string name, auto run, bool weighted = false) {
    benchmark::RegisterBenchmark((prefix + name).c_str(), run, source, weighted,
                                 0u, false, false);
  };
  add("scalar", IrregularRun<T, ScalarTree<T>>);
  add("fixed96", IrregularRun<T, TiledTree<T, 96>>);
  if constexpr (sizeof(T) == 8) {
    add("fixed160", IrregularRun<T, TiledTree<T, 160>>);
  }
  for (bool weighted : {false, true}) {
    std::string suffix = weighted ? "/weighted" : "/uniform";
    add("k7/compact" + suffix, IrregularRun<T, IrregularTree<T, 7>>, weighted);
    add("k7/shared" + suffix, IrregularRun<T, IrregularTree<T, 7, false, true>>,
        weighted);
    add("k7/expanded" + suffix, IrregularRun<T, IrregularTree<T, 7, true>>,
        weighted);
    add("k15/compact" + suffix, IrregularRun<T, IrregularTree<T, 15>>,
        weighted);
    add("k15/expanded" + suffix, IrregularRun<T, IrregularTree<T, 15, true>>,
        weighted);
  }
}

const bool registered = [] {
  RegisterSuite<float>();
  RegisterSuite<double>();
  for (unsigned leaves : {64u, 256u, 1024u, 4096u}) {
    auto add = [&](std::string name, auto run, bool weighted = false,
                   bool shift = false, bool smooth = false) {
      const auto key = "shift/" + std::to_string(leaves) + "/" + name;
      benchmark::RegisterBenchmark(key.c_str(), run, std::string("skew"),
                                   weighted, leaves, shift, smooth);
    };
    add("fixed160", IrregularRun<double, TiledTree<double, 160>>);
    add("scalar", IrregularRun<double, ScalarTree<double>>);
    auto compare = [&](std::string name, auto run) {
      add(name + "/uniform", run);
      add(name + "/matched", run, true);
      add(name + "/shifted", run, true, true);
      add(name + "/smoothed", run, true, true, true);
    };
    compare("shared7",
            IrregularRun<double, IrregularTree<double, 7, false, true>>);
    compare("expanded15",
            IrregularRun<double, IrregularTree<double, 15, true>>);
  }
  for (std::string model : {"balanced", "skew"}) {
    RegisterIrregular<float>(model, model);
    RegisterIrregular<double>(model, model);
  }
  RegisterMicrokernels("skew32", "", 32);
  RegisterMicrokernels("skew33", "", 33);
  RegisterMicrokernels("skew64", "", 64);
  RegisterMicrokernels("skew256", "", 256);
  RegisterMicrokernels("skew1024", "", 1024);
  RegisterEngine("skew256", "", 256);
  RegisterEngine("skew1024", "", 1024);
  RegisterBinned("skew256", "", 256);
  RegisterBinned("skew1024", "", 1024);
  RegisterSamples("skew256", "", 256);
  RegisterSamples("skew1024", "", 1024);
  RegisterSamples("skew1024_coherent", "", 1024, true);
  if (auto dir = std::getenv("PIXIE_CATEGORY_DATA")) {
    for (std::string model : {"airline", "mtpl2"}) {
      auto path = std::string(dir) + "/" + model + ".cat";
      RegisterMicrokernels(model, path);
      RegisterEngine(model, path);
      RegisterBinned(model, path);
      RegisterSamples(model, path);
      RegisterIrregularScore(model, path);
      RegisterIrregular<float>(model, path);
      RegisterIrregular<double>(model, path);
      RegisterMixed<float>("mixed/" + model + "/f32", path);
      RegisterMixed<double>("mixed/" + model + "/f64", path);
    }
  }
  const char* dir = std::getenv("PIXIE_TREE_DATA");
  const auto add = [](const std::string& name, const std::string& path) {
    Register<float>("decision_tree/" + name + "/f32", path);
    Register<double>("decision_tree/" + name + "/f64", path);
  };
  if (dir && *dir) {
    add("airline", std::string(dir) + "/airline.trees");
    add("higgs", std::string(dir) + "/higgs.trees");
  } else {
    add("synthetic", "");
    for (unsigned width : {28u, 1024u}) {
      const auto prefix = "decision_tree/irregular" + std::to_string(width);
      Register<float>(prefix + "/f32", "", width);
      Register<double>(prefix + "/f64", "", width);
    }
  }
  return true;
}();

}  // namespace
}  // namespace pixie::decision_tree
