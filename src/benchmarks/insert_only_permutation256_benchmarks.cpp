#include <benchmark/benchmark.h>
#include <pixie/permutations/experimental/implementations.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <random>
#include <string>
#include <utility>
#include <vector>

namespace {

using pixie::experimental::ArrayPermutation256;
using pixie::experimental::SimdSuccessorPermutation256;
using pixie::experimental::SuccessorPermutation256;

enum class Query { at, inverse, successor };
enum class Enumeration { successor, positions };
enum class History { identity, random_insertions };
enum class InsertPosition { front, middle, back, random };

template <class Order>
Order make_order(const benchmark::State& state) {
  const auto node_count = static_cast<std::size_t>(state.range(0));
  const auto history = static_cast<History>(state.range(1));
  if (history == History::identity) {
    return Order(node_count);
  }

  // Replay the same insertion history for every implementation.
  Order order;
  std::mt19937 rng(42);

  for (std::size_t n = 0; n < node_count; ++n) {
    std::uniform_int_distribution<std::size_t> position(0, n);
    order.insert(position(rng));
  }
  return order;
}

template <class Order>
void report_storage(benchmark::State& state, const Order& order) {
  state.counters["storage_bytes"] = sizeof(Order);
  state.counters["bits_per_node"] = 8.0 * sizeof(Order) / order.size();
}

template <class Order, Query Operation>
void permutation_query(benchmark::State& state) {
  auto order = make_order<Order>(state);
  // Prepare one shuffled batch of positions or IDs before timing begins.
  std::vector<std::size_t> queries(order.size());
  std::iota(queries.begin(), queries.end(), 0);

  if constexpr (Operation == Query::successor) {
    // Every ID except the final one has a successor.
    const auto last_stable_id = order.at(order.size() - 1).value;
    queries.erase(queries.begin() + last_stable_id);
  }

  std::mt19937 rng(43);
  std::shuffle(queries.begin(), queries.end(), rng);

  benchmark::DoNotOptimize(order);
  while (state.KeepRunningBatch(queries.size())) {
    for (auto query : queries) {
      if constexpr (Operation == Query::at) {
        auto result = order.at(query);
        benchmark::DoNotOptimize(result);
      }
      if constexpr (Operation == Query::inverse) {
        const typename Order::Id id{static_cast<std::uint8_t>(query)};
        auto result = order.position_of(id);
        benchmark::DoNotOptimize(result);
      }
      if constexpr (Operation == Query::successor) {
        const typename Order::Id id{static_cast<std::uint8_t>(query)};
        auto result = order.successor(id);
        benchmark::DoNotOptimize(result);
      }
    }
    benchmark::ClobberMemory();
  }

  report_storage(state, order);
}

template <class Order, Enumeration Mode>
void permutation_enumerate(benchmark::State& state) {
  auto order = make_order<Order>(state);
  const auto length = static_cast<std::size_t>(state.range(2));

  std::vector<std::size_t> starts(order.size() - length + 1);
  std::iota(starts.begin(), starts.end(), 0);
  std::mt19937 rng(43);
  std::shuffle(starts.begin(), starts.end(), rng);

  const auto visit = [](typename Order::Id id) {
    benchmark::DoNotOptimize(id);
  };

  benchmark::DoNotOptimize(order);
  while (state.KeepRunningBatch(starts.size() * length)) {
    for (auto first : starts) {
      const auto last = first + length;

      if constexpr (Mode == Enumeration::successor) {
        order.for_each(first, last, visit);
      }
      if constexpr (Mode == Enumeration::positions) {
        for (auto position = first; position < last; ++position) {
          visit(order.at(position));
        }
      }
    }
    benchmark::ClobberMemory();
  }

  report_storage(state, order);
}

template <class Order>
void permutation_insert(benchmark::State& state) {
  const auto initial = make_order<Order>(state);
  constexpr std::size_t kBatchSize = 32;
  std::vector<Order> batch(kBatchSize, initial);
  std::array<std::size_t, kBatchSize> positions;

  const auto insert_position = static_cast<InsertPosition>(state.range(2));
  if (insert_position == InsertPosition::random) {
    std::mt19937 rng(44);
    std::uniform_int_distribution<std::size_t> distribution(0, initial.size());
    std::generate(positions.begin(), positions.end(),
                  [&] { return distribution(rng); });
  } else {
    // Enum values 0, 1, and 2 map to the front, middle, and end positions.
    positions.fill(initial.size() * static_cast<std::size_t>(insert_position) /
                   2);
  }

  benchmark::DoNotOptimize(batch.data());
  while (state.KeepRunningBatch(kBatchSize)) {
    state.PauseTiming();
    std::fill(batch.begin(), batch.end(), initial);
    state.ResumeTiming();

    for (std::size_t i = 0; i < kBatchSize; ++i) {
      auto id = batch[i].insert(positions[i]);
      benchmark::DoNotOptimize(id);
    }
    benchmark::ClobberMemory();
  }

  report_storage(state, initial);
}

template <class Order>
void permutation_growth(benchmark::State& state, InsertPosition pattern) {
  const auto node_count = static_cast<std::size_t>(state.range(0));
  constexpr std::size_t kBatchSize = 32;
  const Order empty;
  std::vector<Order> batch(kBatchSize, empty);

  // Prepare independent random histories, shared across implementations.
  // Before insertion n, the valid positions are [0, n].
  std::vector<std::uint8_t> positions(kBatchSize * node_count);
  std::mt19937 rng(42);
  for (std::size_t i = 0; i < positions.size(); ++i) {
    const auto n = i % node_count;
    const auto position =
        pattern == InsertPosition::random
            ? std::uniform_int_distribution<std::size_t>(0, n)(rng)
            : n * static_cast<std::size_t>(pattern) / 2;
    positions[i] = static_cast<std::uint8_t>(position);
  }

  benchmark::DoNotOptimize(batch.data());
  while (state.KeepRunningBatch(positions.size())) {
    state.PauseTiming();
    std::fill(batch.begin(), batch.end(), empty);
    state.ResumeTiming();

    auto position = positions.begin();
    for (auto& order : batch) {
      for (std::size_t n = 0; n < node_count; ++n) {
        auto id = order.insert(*position++);
        benchmark::DoNotOptimize(id);
      }
    }
    benchmark::ClobberMemory();
  }

  report_storage(state, batch.front());
}

void query_cases(benchmark::internal::Benchmark* row) {
  row->ArgNames({"nodes", "history"})
      ->ArgsProduct({{16, 64, 128, 255, 256},
                     {static_cast<int>(History::identity),
                      static_cast<int>(History::random_insertions)}})
      ->Unit(benchmark::kNanosecond);
}

void enumeration_cases(benchmark::internal::Benchmark* row) {
  row->ArgNames({"nodes", "history", "length"})->Unit(benchmark::kNanosecond);
  for (int nodes : {16, 64, 128, 255, 256}) {
    for (int length : {4, 16, 64, 256}) {
      if (length <= nodes) {
        row->Args({nodes, static_cast<int>(History::identity), length});
        row->Args(
            {nodes, static_cast<int>(History::random_insertions), length});
      }
    }
  }
}

void insertion_cases(benchmark::internal::Benchmark* row) {
  row->ArgNames({"nodes", "history", "position"})
      ->ArgsProduct({{16, 64, 128, 255},
                     {static_cast<int>(History::identity),
                      static_cast<int>(History::random_insertions)},
                     {static_cast<int>(InsertPosition::front),
                      static_cast<int>(InsertPosition::middle),
                      static_cast<int>(InsertPosition::back),
                      static_cast<int>(InsertPosition::random)}})
      ->Unit(benchmark::kNanosecond);
}

template <class Order>
void register_order(const std::string& name) {
  benchmark::RegisterBenchmark(("Permutation256At/" + name).c_str(),
                               permutation_query<Order, Query::at>)
      ->Apply(query_cases);
  benchmark::RegisterBenchmark(("Permutation256PositionOf/" + name).c_str(),
                               permutation_query<Order, Query::inverse>)
      ->Apply(query_cases);
  benchmark::RegisterBenchmark(("Permutation256Successor/" + name).c_str(),
                               permutation_query<Order, Query::successor>)
      ->Apply(query_cases);

  benchmark::RegisterBenchmark(
      ("Permutation256Enumerate/" + name + "/successor").c_str(),
      permutation_enumerate<Order, Enumeration::successor>)
      ->Apply(enumeration_cases);
  benchmark::RegisterBenchmark(
      ("Permutation256Enumerate/" + name + "/positions").c_str(),
      permutation_enumerate<Order, Enumeration::positions>)
      ->Apply(enumeration_cases);

  benchmark::RegisterBenchmark(("Permutation256Insert/" + name).c_str(),
                               permutation_insert<Order>)
      ->Apply(insertion_cases);

  for (const auto& [pattern, label] : {
           std::pair{InsertPosition::back, "append"},
           std::pair{InsertPosition::front, "prepend"},
           std::pair{InsertPosition::middle, "middle"},
           std::pair{InsertPosition::random, "random"},
       }) {
    benchmark::RegisterBenchmark(
        ("Permutation256Growth/" + name + "/" + label).c_str(),
        permutation_growth<Order>, pattern)
        ->ArgName("nodes")
        ->ArgsProduct({{16, 64, 128, 255, 256}})
        ->Unit(benchmark::kNanosecond);
  }
}

const bool registered = [] {
  register_order<ArrayPermutation256<>>("Array");
  register_order<ArrayPermutation256<true>>("SimdArray");
  register_order<SuccessorPermutation256<4>>("SuccessorB4");
  register_order<SuccessorPermutation256<8>>("SuccessorB8");
  register_order<SuccessorPermutation256<12>>("SuccessorB12");
  register_order<SuccessorPermutation256<16>>("SuccessorB16");
  register_order<SuccessorPermutation256<24>>("SuccessorB24");
  register_order<SuccessorPermutation256<32>>("SuccessorB32");
  register_order<SuccessorPermutation256<64>>("SuccessorB64");
  register_order<SuccessorPermutation256<128>>("SuccessorB128");
  register_order<SimdSuccessorPermutation256<4>>("SimdSuccessorB4");
  register_order<SimdSuccessorPermutation256<8>>("SimdSuccessorB8");
  register_order<SimdSuccessorPermutation256<12>>("SimdSuccessorB12");
  register_order<SimdSuccessorPermutation256<16>>("SimdSuccessorB16");
  register_order<SimdSuccessorPermutation256<24>>("SimdSuccessorB24");
  register_order<SimdSuccessorPermutation256<32>>("SimdSuccessorB32");
  register_order<SimdSuccessorPermutation256<64>>("SimdSuccessorB64");
  register_order<SimdSuccessorPermutation256<128>>("SimdSuccessorB128");
  return true;
}();

}  // namespace
