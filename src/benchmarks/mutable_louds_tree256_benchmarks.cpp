#include <benchmark/benchmark.h>
#include <pixie/permutations/experimental/simd_successor_permutation256.h>
#include <pixie/permutations/experimental/successor_permutation256.h>
#include <pixie/tree/experimental/mutable_louds_tree256.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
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

template <class Tree>
std::optional<Tree> ReplayInsertions(const CoverSource& source) {
  std::vector<std::uint32_t> parent_by_id(source.size());
  std::vector<std::size_t> child_rank_by_id(source.size());

  // Record insertion positions indexed by source ID.
  for (std::uint32_t node = 0; node < source.size(); ++node) {
    const auto degree = source.degree(node);

    auto child = source.first_child(node);
    for (std::size_t rank = 0; rank < degree; ++rank) {
      parent_by_id[child] = node;
      child_rank_by_id[child] = rank;
      child = source.next_sibling(child);
    }
  }

  // The selected shapes have creation-order IDs and ascending sibling IDs.
  // Replay their insertions to retain the same ordered topology.
  Tree tree;
  for (std::size_t id = 1; id < source.size(); ++id) {
    const auto parent = tree.find_by_number(parent_by_id[id]);
    const auto leaf = tree.try_insert_leaf(parent, child_rank_by_id[id]);

    if (!leaf || tree.number(*leaf) != id) {
      return std::nullopt;
    }
  }

  return tree;
}

template <class Permutation, TreeWorkload Workload>
void RunBenchmark(benchmark::State& state, CoverShape shape) {
  using Tree = MutableLoudsTree256<Permutation>;

  const auto nodes_count = static_cast<std::size_t>(state.range(0));
  const auto tree = ReplayInsertions<Tree>(CoverSource(nodes_count, shape, 42));
  if (!tree) {
    state.SkipWithError("Could not replay tree insertions");
    return;
  }

  state.counters["tree_bytes"] = sizeof(Tree);
  state.counters["permutation_bytes"] = sizeof(Permutation);
  state.counters["bits_per_node"] = 8.0 * sizeof(Tree) / tree->size();
  state.counters["cursor_bytes"] = sizeof(typename Tree::NodeView);

  if constexpr (Workload == TreeWorkload::kDfs) {
    RunDepthFirstBenchmark<true>(state, *tree, tree->size());
  } else {
    RunExpandedTreeBenchmark<Workload>(state, *tree, tree->size());
  }
}

template <class Permutation, TreeWorkload Workload>
void RegisterWorkload(const char* permutation_name, const char* workload_name) {
  constexpr std::array shapes{
      std::pair{CoverShape::kChain, "chain"},
      std::pair{CoverShape::kStar, "star"},
      std::pair{CoverShape::kBalanced, "balanced"},
      std::pair{CoverShape::kRandomRecursive, "random_recursive"}};

  for (auto [shape, shape_name] : shapes) {
    const auto name = std::string("mutable_louds256/") + workload_name + "/" +
                      permutation_name + "/" + shape_name + "/inserted";

    benchmark::RegisterBenchmark(name.c_str(),
                                 &RunBenchmark<Permutation, Workload>, shape)
        ->ArgNames({"nodes"})
        ->Arg(16)
        ->Arg(64)
        ->Arg(128)
        ->Arg(256)
        ->Unit(benchmark::kNanosecond);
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
