#include <benchmark/benchmark.h>
#include <pixie/permutations/experimental/simd_successor_permutation256.h>
#include <pixie/permutations/experimental/successor_permutation256.h>
#include <pixie/tree/experimental/mutable_louds_tree256.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <random>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "tree_benchmark_helpers.h"
#include "tree_cover_source.h"

namespace {

using namespace pixie::benchmarks;

using pixie::experimental::ArrayPermutation256;
using pixie::experimental::SimdSuccessorPermutation256;
using pixie::experimental::SuccessorPermutation256;
using pixie::tree::experimental::MutableLoudsTree256;

constexpr std::array kShapes{
    std::pair{CoverShape::kChain, "chain"},
    std::pair{CoverShape::kStar, "star"},
    std::pair{CoverShape::kBalanced, "balanced"},
    std::pair{CoverShape::kRandomRecursive, "random_recursive"}};

enum class ChildPosition { kPrepend, kMiddle, kAppend, kRandom };

struct LeafInsertion {
  std::uint8_t parent;
  std::size_t child_rank;
};

std::vector<LeafInsertion> MakeInsertions(std::size_t nodes,
                                          CoverShape shape,
                                          ChildPosition position,
                                          std::uint64_t seed) {
  const CoverSource source(nodes, shape, seed);
  std::vector<LeafInsertion> insertions(nodes - 1);

  // Siblings have ascending creation IDs, so rank is the parent's degree
  // immediately before this child is inserted.
  for (std::uint32_t node = 0; node < source.size(); ++node) {
    const auto degree = source.degree(node);

    auto child = source.first_child(node);
    for (std::size_t rank = 0; rank < degree; ++rank) {
      insertions[child - 1] = {static_cast<std::uint8_t>(node), rank};
      child = source.next_sibling(child);
    }
  }

  std::mt19937_64 random(seed ^ 0x9e3779b97f4a7c15ULL);
  for (auto& insertion : insertions) {
    auto& rank = insertion.child_rank;
    switch (position) {
      case ChildPosition::kPrepend:
        rank = 0;
        break;
      case ChildPosition::kMiddle:
        rank /= 2;
        break;
      case ChildPosition::kAppend:
        break;
      case ChildPosition::kRandom:
        rank = std::uniform_int_distribution<std::size_t>(0, rank)(random);
        break;
    }
  }
  return insertions;
}

template <class Tree>
auto InsertLeaf(Tree& tree, const LeafInsertion& insertion) {
  return tree.try_insert_leaf(typename Tree::NodeId{insertion.parent},
                              insertion.child_rank);
}

template <class Tree>
bool ReplayInsertions(Tree& tree, std::span<const LeafInsertion> insertions) {
  for (const auto& insertion : insertions) {
    const auto id = tree.size();
    const auto leaf = InsertLeaf(tree, insertion);
    if (!leaf || tree.number(*leaf) != id) {
      return false;
    }
  }
  return true;
}

template <class Permutation>
void ReportStorage(benchmark::State& state, std::size_t nodes) {
  using Tree = MutableLoudsTree256<Permutation>;
  state.counters["tree_bytes"] = sizeof(Tree);
  state.counters["permutation_bytes"] = sizeof(Permutation);
  state.counters["cursor_bytes"] = sizeof(typename Tree::NodeView);
  state.counters["bits_per_node"] = 8.0 * sizeof(Tree) / nodes;
  state.counters["nodes"] = nodes;
}

template <class Permutation, TreeWorkload Workload>
void RunNavigationBenchmark(benchmark::State& state, CoverShape shape) {
  using Tree = MutableLoudsTree256<Permutation>;

  const auto nodes = static_cast<std::size_t>(state.range(0));
  const auto insertions =
      MakeInsertions(nodes, shape, ChildPosition::kAppend, 42);
  Tree tree;
  if (!ReplayInsertions(tree, insertions)) {
    state.SkipWithError("Could not replay tree insertions");
    return;
  }

  ReportStorage<Permutation>(state, tree.size());

  if constexpr (Workload == TreeWorkload::kDfs) {
    RunDepthFirstBenchmark<true>(state, tree, tree.size());
  } else {
    RunExpandedTreeBenchmark<Workload>(state, tree, tree.size());
  }
}

template <class Permutation, bool Growth>
void RunMutationBenchmark(benchmark::State& state,
                          CoverShape shape,
                          ChildPosition position) {
  using Tree = MutableLoudsTree256<Permutation>;

  const auto nodes = static_cast<std::size_t>(state.range(0));
  const auto final_nodes = Growth ? nodes : nodes + 1;
  const auto edits_per_tree = Growth ? nodes - 1 : 1;
  constexpr std::size_t kBatchSize = 32;

  std::vector<Tree> initial;
  initial.reserve(kBatchSize);
  std::vector<LeafInsertion> measured;
  measured.reserve(kBatchSize * edits_per_tree);

  // Build independent histories, sharing the seeds across permutation policies.
  // A single insertion times the last edit; growth times the entire history.
  for (std::size_t i = 0; i < kBatchSize; ++i) {
    const auto insertions =
        MakeInsertions(final_nodes, shape, position, 42 + i);
    const std::span<const LeafInsertion> trace(insertions);

    const auto setup_size = trace.size() - edits_per_tree;
    const auto setup_insertions = trace.first(setup_size);
    const auto measured_insertions = trace.last(edits_per_tree);

    Tree tree;
    if (!ReplayInsertions(tree, setup_insertions)) {
      state.SkipWithError("Could not prepare tree");
      return;
    }

    auto check = tree;
    if (!ReplayInsertions(check, measured_insertions) ||
        check.size() != final_nodes) {
      state.SkipWithError("Could not replay measured insertions");
      return;
    }

    initial.push_back(tree);
    measured.insert(measured.end(), measured_insertions.begin(),
                    measured_insertions.end());
  }

  auto batch = initial;
  benchmark::DoNotOptimize(batch.data());
  while (state.KeepRunningBatch(measured.size())) {
    state.PauseTiming();
    std::copy(initial.begin(), initial.end(), batch.begin());
    state.ResumeTiming();

    auto insertion = measured.begin();
    for (auto& tree : batch) {
      for (std::size_t i = 0; i < edits_per_tree; ++i) {
        auto leaf = InsertLeaf(tree, *insertion++);
        benchmark::DoNotOptimize(leaf);
      }
    }
    benchmark::ClobberMemory();
  }

  for (const auto& tree : batch) {
    if (tree.size() != final_nodes) {
      state.SkipWithError("Incorrect tree size after measured insertions");
      return;
    }
  }

  ReportStorage<Permutation>(state, nodes);
  state.SetItemsProcessed(state.iterations());
}

template <class Permutation, TreeWorkload Workload>
void RegisterWorkload(const char* permutation_name, const char* workload_name) {
  for (auto [shape, shape_name] : kShapes) {
    const auto name = std::string("mutable_louds256/") + workload_name + "/" +
                      permutation_name + "/" + shape_name + "/inserted";

    benchmark::RegisterBenchmark(
        name.c_str(), &RunNavigationBenchmark<Permutation, Workload>, shape)
        ->ArgNames({"nodes"})
        ->Arg(16)
        ->Arg(64)
        ->Arg(128)
        ->Arg(256)
        ->Unit(benchmark::kNanosecond);
  }
}

template <class Permutation, bool Growth>
void RegisterMutations(const char* permutation_name) {
  constexpr std::array positions{std::pair{ChildPosition::kAppend, "append"},
                                 std::pair{ChildPosition::kPrepend, "prepend"},
                                 std::pair{ChildPosition::kMiddle, "middle"},
                                 std::pair{ChildPosition::kRandom, "random"}};

  for (auto [shape, shape_name] : kShapes) {
    for (auto [position, position_name] : positions) {
      // A chain's next parent is always a leaf, so every child rank is zero.
      if (shape == CoverShape::kChain && position != ChildPosition::kAppend) {
        continue;
      }
      const auto name = std::string("mutable_louds256/") +
                        (Growth ? "growth/" : "insert_leaf/") +
                        permutation_name + "/" + shape_name + "/" +
                        position_name;
      benchmark::RegisterBenchmark(name.c_str(),
                                   &RunMutationBenchmark<Permutation, Growth>,
                                   shape, position)
          ->ArgNames({"nodes"})
          ->Arg(16)
          ->Arg(64)
          ->Arg(128)
          ->Arg(Growth ? 256 : 255)
          ->Unit(benchmark::kNanosecond);
    }
  }
}

template <class Permutation>
void RegisterPermutation(const char* name) {
  RegisterWorkload<Permutation, TreeWorkload::kDfs>(name, "dfs");
  RegisterWorkload<Permutation, TreeWorkload::kDfsChildren>(name,
                                                            "dfs_children");
  RegisterWorkload<Permutation, TreeWorkload::kRandomPath>(name, "random_path");
  RegisterWorkload<Permutation, TreeWorkload::kRandomPathChildren>(
      name, "random_path_children");

  RegisterMutations<Permutation, false>(name);
  RegisterMutations<Permutation, true>(name);
}

const bool registered = [] {
  RegisterPermutation<ArrayPermutation256<>>("Array");
  RegisterPermutation<ArrayPermutation256<true>>("SimdArray");
  RegisterPermutation<SuccessorPermutation256<16>>("SuccessorB16");
  RegisterPermutation<SimdSuccessorPermutation256<4>>("SimdSuccessorB4");
  RegisterPermutation<SimdSuccessorPermutation256<8>>("SimdSuccessorB8");
  return true;
}();

}  // namespace
