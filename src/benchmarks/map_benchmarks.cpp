#include <benchmark/benchmark.h>
#include <pixie/map/implementations.h>

#include <chrono>
#include <random>

#include "map/unordered_map.h"

const size_t kIterationBatch = 1 << 10;

template <typename F>
void custom_iteration_time(benchmark::State& state, F fun) {
  auto start = std::chrono::high_resolution_clock::now();
  fun();
  auto end = std::chrono::high_resolution_clock::now();
  state.SetIterationTime(std::chrono::duration<double>(end - start).count());
}

std::pair<uint64_t, uint64_t> random_balanced_mask(std::mt19937_64& rng) {
  static std::uniform_int_distribution<uint64_t> dstm;
  static std::uniform_int_distribution<uint8_t> dstl(0, 63);
  auto m1 = dstm(rng);
  auto shift = dstl(rng);
  auto m2 = (~m1 >> shift) | (~m1 << (64 - shift));
  return {m1, m2};
}

template <typename T>
T quarter_filled(size_t n, std::mt19937_64& rng) {
  T map(n * 2);
  std::uniform_int_distribution<uint64_t> dst;
  for (uint64_t i = 0; i < n; i += (1 << 7)) {
    auto [m1, m2] = random_balanced_mask(rng);
    for (int j = 0; j < 1 << 6; ++j) {
      if (m1 >> j & 1) {
        map.put_unchecked(i + j, j + j);
      }
    }
    for (int j = 0; j < 1 << 6; ++j) {
      if (m2 >> j & 1) {
        map.put_unchecked(i + j + (1 << 6), i + j + (1 << 6));
      }
    }
  }
  return map;
}

template <typename T>
void put_unchecked_empty(benchmark::State& state) {
  uint64_t n = state.range(0);
  uint64_t key = n;
  T map;
  for (auto _ : state) {
    if (key >= n) {
      map = T(state.range(0));
      key = 0;
    }
    custom_iteration_time(state, [&]() {
      for (size_t it = 0; it < kIterationBatch; ++it) {
        map.put_unchecked(key, key);
        ++key;
      }
    });
  }
  benchmark::DoNotOptimize(map);
}

template <typename T>
void put(benchmark::State& state) {
  size_t n = state.range(0);
  uint64_t key = n;
  std::mt19937_64 rng(228);
  T map;
  uint64_t value = n;
  for (auto _ : state) {
    if (key >= n) {
      map = quarter_filled<T>(state.range(0), rng);
      key = 0;
    }
    custom_iteration_time(state, [&]() {
      for (size_t it = 0; it < kIterationBatch; ++it) {
        map.put(key++, value++);
      }
    });
  }
  benchmark::DoNotOptimize(map);
}

template <typename T>
void update(benchmark::State& state) {
  size_t n = state.range(0);
  uint64_t key = n;
  uint64_t value = n;
  std::mt19937_64 rng(228);
  T map = quarter_filled<T>(n, rng);
  for (auto _ : state) {
    if (key >= n) {
      map = quarter_filled<T>(state.range(0), rng);
      key = 0;
    }
    custom_iteration_time(state, [&]() {
      for (size_t it = 0; it < kIterationBatch; ++it) {
        map.update(key++, value++);
      }
    });
  }
  benchmark::DoNotOptimize(map);
}

template <typename T>
void erase(benchmark::State& state) {
  size_t n = state.range(0);
  uint64_t key = n;
  std::mt19937_64 rng(228);
  T map = quarter_filled<T>(n, rng);
  for (auto _ : state) {
    if (key >= n) {
      map = quarter_filled<T>(state.range(0), rng);
      key = 0;
    }
    custom_iteration_time(state, [&]() {
      for (size_t it = 0; it < kIterationBatch; ++it) {
        map.erase(key++);
      }
    });
  }
  benchmark::DoNotOptimize(map);
}

template <typename T>
void get(benchmark::State& state) {
  size_t n = state.range(0);
  uint64_t key = n;
  std::mt19937_64 rng(228);
  T map = quarter_filled<T>(n, rng);
  for (auto _ : state) {
    if (key >= n) {
      map = quarter_filled<T>(state.range(0), rng);
      key = 0;
    }
    custom_iteration_time(state, [&]() {
      for (size_t it = 0; it < kIterationBatch; ++it) {
        uint64_t value = 0xbadd1e;
        map.get(key++, &value);
        benchmark::DoNotOptimize(value);
      }
    });
  }
  benchmark::DoNotOptimize(map);
}

void benchmark_args(benchmark::internal::Benchmark* bench) {
  bench->Range(1 << 13, 1 << 25)
      ->UseManualTime()
      ->Unit(benchmark::kMicrosecond);
}

template <typename T>
void register_map(std::string name) {
  benchmark_args(benchmark::RegisterBenchmark(name + "/put-unchecked/empty",
                                              &put_unchecked_empty<T>));
  benchmark_args(
      benchmark::RegisterBenchmark(name + "/put/half-filled", &put<T>));
  benchmark_args(
      benchmark::RegisterBenchmark(name + "/update/half-filled", &update<T>));
  benchmark_args(
      benchmark::RegisterBenchmark(name + "/erase/half-filled", &erase<T>));
  benchmark_args(
      benchmark::RegisterBenchmark(name + "/get/half-filled", &get<T>));
}

void register_benchmarks() {
  register_map<pixie::UnorderedMap<uint64_t, uint64_t>>(
      std::string("stl-unordered-map"));
#ifdef PIXIE_TPHT_SUPPORT
  register_map<pixie::Tpht<true, false>>(std::string("tpht-fixed-chained"));
  register_map<pixie::Tpht<false, false>>(
      std::string("tpht-resizeable-chained"));
  register_map<pixie::Tpht<true, true>>(std::string("tpht-resizeable-flatten"));
  register_map<pixie::Tpht<false, true>>(
      std::string("tpht-resizeable-flatten"));
#endif
}

signed main(int argc, char** argv) {
  benchmark::MaybeReenterWithoutASLR(argc, argv);
  benchmark::Initialize(&argc, argv);
  register_benchmarks();
  benchmark::RunSpecifiedBenchmarks();
  benchmark::Shutdown();
  return 0;
}
