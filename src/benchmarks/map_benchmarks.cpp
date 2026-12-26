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

void dedup(std::vector<uint64_t>& vec) {
  std::sort(vec.begin(), vec.end());
  vec.erase(std::unique(vec.begin(), vec.end()), vec.end());
}

std::vector<uint64_t> random_keys(size_t n, std::mt19937_64& rng) {
  std::vector<uint64_t> result;
  result.reserve(n);
  std::uniform_int_distribution<uint64_t> dst;
  while (result.size() < n) {
    for (size_t i = result.size(); i < n; ++i) {
      result.push_back(dst(rng));
    }
    dedup(result);
  }
  return result;
}

template <DomainHit Hit>
std::vector<bool> balanced_mask(size_t n, std::mt19937_64& rng) {
  std::vector<bool> result(n);
  for (size_t i = 0; i < n / 2; ++i) {
    if constexpr (Hit == DomainHit::Miss) {
      result[i + n / 2] = true;
    } else {
      result[i] = true;
    }
  }
  if constexpr (Hit == DomainHit::Random) {
    std::reverse(result.begin() + n / 4, result.begin() + 3 * n / 4);
    std::shuffle(result.begin(), result.begin() + n / 2, rng);
  }
  return result;
}

template <typename T, DomainHit Hit>
std::pair<T, std::vector<uint64_t>> prepare_map(size_t n,
                                                std::mt19937_64& rng) {
  T mp(n);
  std::vector<uint64_t> keys = random_keys(n, rng);
  std::vector<bool> mask = balanced_mask<Hit>(n, rng);
  for (size_t i = 0; i < n; ++i) {
    if (mask[i]) {
      mp.put_unchecked(keys[i], keys[i]);
    }
  }
  return std::make_pair(std::move(mp), std::move(keys));
}

template <typename T>
void put_workload(T& map, std::vector<uint64_t>& keys) {
  size_t n = keys.size();
  for (size_t i = 0; i < n / 2; ++i) {
    map.put(keys[i], keys[i]);
  }
}

template <typename T>
void get_workload(T& map, std::vector<uint64_t>& keys) {
  size_t n = keys.size();
  uint64_t vsum = 0, val;
  for (size_t i = 0; i < n / 2; ++i) {
    if (map.get(keys[i], &val)) {
      vsum += val;
    }
  }
  benchmark::DoNotOptimize(vsum);
}

template <typename T>
void update_workload(T& map, std::vector<uint64_t>& keys) {
  size_t n = keys.size();
  for (size_t i = 0; i < n / 2; ++i) {
    map.update(keys[i], keys[i]);
  }
}

template <typename T>
void erase_workload(T& map, std::vector<uint64_t>& keys) {
  size_t n = keys.size();
  for (size_t i = 0; i < n / 2; ++i) {
    map.erase(keys[i]);
  }
}

template <typename T, DomainHit Hit, typename Workload>
void bench(benchmark::State& state, Workload workload) {
  size_t n = state.range(0);
  std::mt19937_64 rng(0xbadd1e);
  for (auto _ : state) {
    state.PauseTiming();
    {
      auto [map, keys] = prepare_map<T, Hit>(n, rng);
      state.ResumeTiming();
      workload(map, keys);
      state.PauseTiming();
      benchmark::DoNotOptimize(map);
    }
    state.ResumeTiming();
  }
  state.SetItemsProcessed(state.iterations() * (n / 2));
}

template <typename T>
void put_unchecked_benchmark(benchmark::State& state) {
  size_t n = state.range(0);
  std::mt19937_64 rng(0xbadd1e);
  for (auto _ : state) {
    state.PauseTiming();
    {
      T map(n);
      auto keys = random_keys(n, rng);
      state.ResumeTiming();
      for (auto key : keys) {
        map.put_unchecked(key, key);
      }
      state.PauseTiming();
      benchmark::DoNotOptimize(map);
    }
    state.ResumeTiming();
  }
  state.SetItemsProcessed(state.iterations() * n);
}

template <typename T, DomainHit Hit>
void put_benchmark(benchmark::State& state) {
  bench<T, Hit>(state, put_workload<T>);
}

template <typename T, DomainHit Hit>
void update_benchmark(benchmark::State& state) {
  bench<T, Hit>(state, update_workload<T>);
}

template <typename T, DomainHit Hit>
void erase_benchmark(benchmark::State& state) {
  bench<T, Hit>(state, erase_workload<T>);
}

template <typename T, DomainHit Hit>
void get_benchmark(benchmark::State& state) {
  bench<T, Hit>(state, get_workload<T>);
}

void register_benchmark(const std::string name,
                        benchmark::internal::Function* fn) {
  benchmark::RegisterBenchmark(name, fn)->Range(1 << 8, 1 << 25);
}

template <typename T>
void register_map(std::string name) {
  register_benchmark(name + "/put-unchecked/miss", &put_unchecked_benchmark<T>);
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
