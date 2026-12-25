#include <benchmark/benchmark.h>
#include <pixie/map/implementations.h>

#include <chrono>
#include <random>

#include "map/unordered_map.h"

enum class DomainHit {
  Hit,     // Keys are present int the domain
  Miss,    // Keys are not present in the domain
  Random,  // Keys are unpredictably present or not present
};

template <typename T>
using ProduceMap = std::function<T()>;

template <typename T>
using RunWorkload = std::function<void(T&)>;

template <typename T>
void run_benchmark(benchmark::State& state,
                   ProduceMap<T> pm,
                   RunWorkload<T> rw) {
  for (auto _ : state) {
    state.PauseTiming();
    {
      T map = pm();
      state.ResumeTiming();
      rw(map);
      state.PauseTiming();
      benchmark::DoNotOptimize(map);
    }
    state.ResumeTiming();
  }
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
T random_half_filled(size_t n, std::mt19937_64& rng) {
  T map(n);
  std::uniform_int_distribution<uint64_t> dst;
  for (uint64_t i = 0; i < n; i += (1 << 7)) {
    auto [m1, m2] = random_balanced_mask(rng);
    for (int j = 0; j < 1 << 6; ++j) {
      if (m1 >> j & 1) {
        map.put_unchecked(i + j, i + j);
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
T first_half_filled(size_t n) {
  T map(n);
  std::uniform_int_distribution<uint64_t> dst;
  for (uint64_t i = 0; i < n / 2; ++i) {
    map.put_unchecked(i, i);
  }
  return map;
}

template <typename T>
T second_half_filled(size_t n) {
  T map(n);
  std::uniform_int_distribution<uint64_t> dst;
  for (uint64_t i = n / 2; i < n; ++i) {
    map.put_unchecked(i, i);
  }
  return map;
}

template <typename T>
void put_unchecked_empty(benchmark::State& state) {
  uint64_t n = state.range(0);
  uint64_t key = n;
  T map;
  run_benchmark<T>(
      state, [&]() { return T(state.range(0)); },
      [&](T& map) {
        for (uint64_t i = 0; i < n; ++i) {
          map.put_unchecked(key, key);
          ++key;
          benchmark::DoNotOptimize(map);
        }
      });
  state.SetItemsProcessed(state.iterations() * n);
}

template <typename T, DomainHit Hit>
T produce_map(size_t n, std::mt19937_64& rng) {
  if constexpr (Hit == DomainHit::Random) {
    return random_half_filled<T>(n, rng);
  } else {
    if constexpr (Hit == DomainHit::Hit) {
      return first_half_filled<T>(n);
    } else {
      return second_half_filled<T>(n);
    }
  }
}

template <typename T>
using Workload = std::function<void(T&, uint64_t, uint64_t)>;

template <typename T>
Workload<T> put_workload = [](T& map, uint64_t key, uint64_t value) {
  map.put(key, value);
  benchmark::DoNotOptimize(map);
};

template <typename T>
Workload<T> update_workload = [](T& map, uint64_t key, uint64_t value) {
  map.update(key, value);
  benchmark::DoNotOptimize(map);
};

template <typename T>
Workload<T> erase_workload = [](T& map, uint64_t key, uint64_t) {
  map.erase(key);
  benchmark::DoNotOptimize(map);
};

template <typename T>
Workload<T> get_workload = [](T& map, uint64_t key, uint64_t value) {
  map.get(key, &value);
  benchmark::DoNotOptimize(map);
  benchmark::DoNotOptimize(value);
};

template <typename T, DomainHit Hit>
void generic_benchmark(benchmark::State& state, Workload<T> Wl) {
  size_t n = state.range(0);
  std::mt19937_64 rng(228);
  run_benchmark<T>(
      state, [&]() { return produce_map<T, Hit>(n, rng); },
      [&](T& map) {
        uint64_t key = 0, value = 0;
        for (uint64_t i = 0; i < n / 2; ++i) {
          Wl(map, key++, value++);
        }
      });
  state.SetItemsProcessed(state.iterations() * (n / 2));
}

template <typename T, DomainHit Hit>
void put_benchmark(benchmark::State& state) {
  generic_benchmark<T, Hit>(state, put_workload<T>);
}

template <typename T, DomainHit Hit>
void update_benchmark(benchmark::State& state) {
  generic_benchmark<T, Hit>(state, update_workload<T>);
}

template <typename T, DomainHit Hit>
void erase_benchmark(benchmark::State& state) {
  generic_benchmark<T, Hit>(state, erase_workload<T>);
}

template <typename T, DomainHit Hit>
void get_benchmark(benchmark::State& state) {
  generic_benchmark<T, Hit>(state, get_workload<T>);
}

void register_benchmark(const std::string name,
                        benchmark::internal::Function* fn) {
  benchmark::RegisterBenchmark(name, fn)->RangeMultiplier(2)->Range(1 << 13, 1 << 25);
}

template <typename T>
void register_map(std::string name) {
  register_benchmark(name + "/put-unchecked/miss", &put_unchecked_empty<T>);
  register_benchmark(name + "/put/hit", &put_benchmark<T, DomainHit::Hit>);
  register_benchmark(name + "/put/miss", &put_benchmark<T, DomainHit::Miss>);
  register_benchmark(name + "/put/random",
                     &put_benchmark<T, DomainHit::Random>);
  register_benchmark(name + "/update/hit",
                     &update_benchmark<T, DomainHit::Hit>);
  register_benchmark(name + "/update/miss",
                     &update_benchmark<T, DomainHit::Miss>);
  register_benchmark(name + "/update/random",
                     &update_benchmark<T, DomainHit::Random>);
  register_benchmark(name + "/erase/hit", &erase_benchmark<T, DomainHit::Hit>);
  register_benchmark(name + "/erase/miss",
                     &erase_benchmark<T, DomainHit::Miss>);
  register_benchmark(name + "/erase/random",
                     &erase_benchmark<T, DomainHit::Random>);
  register_benchmark(name + "/get/hit", &get_benchmark<T, DomainHit::Hit>);
  register_benchmark(name + "/get/miss", &get_benchmark<T, DomainHit::Miss>);
  register_benchmark(name + "/get/random",
                     &get_benchmark<T, DomainHit::Random>);
}

void register_benchmarks() {
  register_map<pixie::UnorderedMap<uint64_t, uint64_t>>(
      std::string("stl-unordered-map"));
#ifdef PIXIE_TPHT_SUPPORT
  register_map<pixie::Tpht<true, false>>(std::string("tpht-fixed-chained"));
  register_map<pixie::Tpht<false, false>>(
      std::string("tpht-resizeable-chained"));
  register_map<pixie::Tpht<true, true>>(std::string("tpht-fixed-flatten"));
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
