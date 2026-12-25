# Pixie

<img src="https://raw.githubusercontent.com/Malkovsky/pixie/main/src/docs/images/logo.png" alt="Pixie logo" width="256" align="left" style="float: left; margin-right: 16px; margin-bottom: 8px;" />

[![Build & Test](https://github.com/Malkovsky/pixie/actions/workflows/build-test.yml/badge.svg?branch=main)](https://github.com/Malkovsky/pixie/actions/workflows/build-test.yml)
[![codecov](https://codecov.io/github/Malkovsky/pixie/graph/badge.svg?token=413VBX7M2U)](https://codecov.io/github/Malkovsky/pixie)
[![Documentation](https://img.shields.io/badge/docs-doxygen-green.svg)](https://malkovsky.github.io/pixie/)
[![Pixie CLI release](https://img.shields.io/github/v/release/Malkovsky/pixie-cli?label=CLI)](https://github.com/Malkovsky/pixie-cli#install-on-linux-x86-64)
[![Pixie Python package on PyPI](https://img.shields.io/pypi/v/pixie-py?label=Python)](https://pypi.org/project/pixie-py/)

`pixie` is a **succinct data structures library**. A general concept behind this kind of structures is to be very compact yet still processible without total decompression. One might want this kind of structures in a case when storage space is limited and CPU performance is not tight as typically succinct structures are behind in performance compared to traditional data structures.

<br clear="left" />

## Outline

- **Rank/select support**: fundamental primitive to efficiently map bits and their positions in a bit vector with $\approx 3.5\%$ overhead for rank and select for both $0$ and $1$. [Rank-select benchmarks](https://malkovsky.github.io/pixie/benchmarks_rank_select.html)
- **Range min-max tree**: fundamental primitive for excess queries, i.e. $E[k]=2\sum_{i=0}^kB[i]-k$, the main query is to find the first position after $j$ where $E[i]=t$ for some target value $t$, it is in general on par with [SDSL](https://github.com/simongog/sdsl-lite/blob/master/include/sdsl/bp_support_sada.hpp)'s implementation 
- **Rooted ordered trees**: `pixie::tree` provides BP, DFUDS, LOUDS and ForestCover with a common navigation and endpoint-path API. See the [tree guide](include/pixie/tree/README.md) and [traversal benchmarks](https://malkovsky.github.io/pixie/benchmarks_trees.html).
- **Wavelet tree**, i.e. static structure that supposts rank/select on arbitrary finite alphabets, supports building a Huffman archieve with $\mathcal{O}(\ell\log \sigma)$ extraction of arbitrary segment with length $\ell$ over an alphabet of size $\sigma$.
- Succinct **cartesian tree** and a state of the art solution to static **RMQ** (array is immutable, queries are not known in advance).
- Several classes to work with **permutations** and **permutable sequences** supporting fast cyclic shift operations, as an example `pixie::SortedPermutableSequence` provides the same functionality as `std::multiset` with almost the same performance while having much less overhead due to flat structure and supporting $\mathcal{O}(\log n)$ cyclic shifts. 

---

## AI Note

The project is AI-friendly and heavily AI-assisted especially in low-level kernels and vast experimentation. As a side-effect the project might seem swolen, sloppy or just too verbosed. If you want to use Pixie but don't find it easier due to AI involvement, you can leave an issue with the [humanization required](https://github.com/Malkovsky/pixie/issues?q=is%3Aissue%20is%3Aopen%20label%3A%22humanization%20required%22) label or reach out to me [@Malkovsky](https://github.com/Malkovsky).

## Getting started

Pixie requires C++20 and CMake 3.25 or newer. It is a header-only library and
is intended to be used via CMake FetchContent and the `pixie::pixie` target:

```cmake
include(FetchContent)

FetchContent_Declare(
  pixie
  GIT_REPOSITORY https://github.com/Malkovsky/pixie.git
  GIT_TAG <release-tag-or-commit>
)
FetchContent_MakeAvailable(pixie)

target_link_libraries(my_target PRIVATE pixie::pixie)
```

Pixie exposes lightweight CRTP contracts and catalogs of concrete
implementations. For example, check the `pixie/rmq/implementations.h` to see all the available implementations for RMQ and include what you need.

```cpp
#include <array>
#include <span>

#include <pixie/rmq/implementations.h>

const std::array<int, 6> values = {7, 3, 5, 1, 4, 1};
const pixie::rmq::HybridBTree<int> rmq{std::span<const int>(values)};

const auto position = rmq.arg_min(1, 6);  // 3: first minimum in [1, 6)
const auto minimum = rmq.range_min(1, 6); // 1
```

---

## Tests and benchmarks

Standalone Pixie builds automatically use an installed `sccache`, or `ccache`
when `sccache` is unavailable. All configure presets enable
`PIXIE_COMPILER_CACHE`; builds also work when neither tool is installed.
Explicit `CMAKE_C_COMPILER_LAUNCHER` and `CMAKE_CXX_COMPILER_LAUNCHER` settings,
including empty values, take precedence. Pixie does not select launchers when
included by another project.

To disable automatic discovery or select a specific launcher:

```bash
cmake --preset release -DPIXIE_COMPILER_CACHE=OFF
cmake --preset release -DCMAKE_CXX_COMPILER_LAUNCHER=ccache
```

Pixie's headers select kernels from the consuming target's compiler flags.
Use the same ISA flags throughout a program that includes Pixie's headers.
A plain core build honors your compiler or toolchain flags. On x86-64, this
build targets the local CPU with BMI2 disabled.

```bash
cmake -S . -B build/local-no-bmi2 -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS="-march=native -mno-bmi2"
cmake --build build/local-no-bmi2
ctest --test-dir build/local-no-bmi2 --output-on-failure
```

Core has matching configure, build, and test presets for four x86-64 profiles.

| Preset | CPU flags |
| --- | --- |
| `sse2` | `-march=x86-64` |
| `avx2` | `-march=x86-64 -mavx2` |
| `x86-64-v3` | `-march=x86-64-v3` (includes AVX2 and BMI2) |
| `avx512-full` | `-march=x86-64-v4 -mavx512vpopcntdq -mavx512bitalg -mavx512vbmi -mavx512vbmi2` |

Use `-DPIXIE_CPU_PROFILE=<profile>` to pair a profile with a different build
configuration. The benchmark presets select the `native` profile by default.
Leave the profile empty in a custom configuration to choose the ISA flags
yourself.

The standard test presets run the routine suite. After building the
`release` preset, use `ctest --preset heavy` to run the large stress cases.

The native RmM implementation is `pixie::RmMBTree<HighCacheLines, LowFanout,
RankSelect>`. It borrows immutable encoding words and owns its index metadata.
The former `pixie::experimental::RmMBTree` namespace and legacy `RmMTree`
implementation have been retired, including the latter's serialization API.
RmMBTree now serializes its hierarchy and rank/select metadata independently of
its source bits. Tree artifacts compose the encoding and navigation backend;
the bounded root navigation index has a separate artifact. See
[tree serialization and ownership](include/pixie/tree/README.md).

### Binary artifacts

`pixie::inspect_artifact(reader)` in `<pixie/artifact.h>` returns the kind,
format version and total byte length without advancing the reader. The common
header starts with eight ASCII signature bytes, followed by one numeric version
byte, seven zero bytes and a little-endian 64-bit length including the header.

| Object | Signature |
| --- | --- |
| BP, LOUDS, DFUDS and ForestCover trees | `PXBPTREE`, `PXLOTREE`, `PXDFTREE`, `PXFCTREE` |
| Packed and monotone integer vectors | `PXINTVEC`, `PXMONVEC` |
| Static permutation | `PXPERMUT` |
| Baseline and compressed rank/select metadata | `PXRSBASE`, `PXRSCOMP` |
| RmM B-tree and Cartesian hybrid B-tree RMQ | `PXRMMBTR`, `PXCHBRMQ` |
| Wavelet tree and file archive | `PXWVTREE`, `PXARCHIV` |

Typed readers also accept artifacts written by core v1.0.0. The common header
uses format version 2 for `PXINTVEC` and `PXPERMUT`, and version 1 for the
other signatures above.

`pixie::StaticPermutation` in `<pixie/permutations/static_permutation.h>`
accepts a span of source ordinals in destination order. For an associated
array, `reordered[d] = original[p[d]]` and `p.inverse(s)` gives the new
position of source row `s`. The artifact stores the forward map. Loading
validates the bijection and builds its packed inverse. An identity map
stores only its size.

Pixie uses CTest for its internal suite:

```sh
cmake --preset release
cmake --build --preset release
ctest --preset release
```

To benchmark another implementation against Pixie, implement the corresponding
interface and register it in the family benchmark harness.

Here's an example using the optional SDSL RmM available for  comparison through the
all-backends preset:

```sh
cmake --preset benchmark-all-backends
cmake --build --preset benchmark-all-backends
./build/benchmark-all-backends/rmm_sdsl_benchmarks
```

`SdslRmMTree` adapts `sdsl::bp_support_sada<>` to the same CRTP facade as
Pixie's native RmM implementations. The following abridged excerpt shows the
connection; the full adapter is in `include/pixie/rmm/sdsl.h`.

```cpp
#ifdef SDSL_SUPPORT
class SdslRmMTree : public RmMBase<SdslRmMTree> {
 public:
  using BpSupport = sdsl::bp_support_sada<>;
  static constexpr std::size_t npos = RmMBase<SdslRmMTree>::npos;

  std::size_t size_impl() const { return size_; }

  std::size_t rank1_impl(std::size_t end_position) const {
    if (size_ == 0 || end_position == 0) {
      return 0;
    }
    return tree_.rank(std::min(end_position, size_) - 1);
  }

  std::size_t close_impl(std::size_t open_position) const {
    if (size_ == 0) {
      return 0;
    }
    const std::size_t position = tree_.find_close(open_position);
    return position < size_ ? position : npos;
  }

 private:
  std::size_t size_{};
  sdsl::bit_vector bits_;
  BpSupport tree_;
};
#endif
```

The remaining `*_impl()` methods complete the `RmMBase` contract; benchmarks
call the inherited public facade, not SDSL-specific methods.

## Example Usage

```cpp
#include <array>
#include <cstdint>
#include <span>

#include <pixie/wavelet_tree/implementations.h>

int main() {
  const std::array<std::uint64_t, 6> text = {2, 0, 1, 2, 1, 0};
  pixie::WaveletTree<std::uint64_t> tree(
      3, std::span<const std::uint64_t>(text));

  const auto ones_before_five = tree.rank(1, 5);  // 2
  const auto second_two = tree.select(2, 2);      // 3
  const auto segment = tree.get_segment(1, 4);    // {0, 1, 2}
}
```

## License

Copyright 2026 Pixie contributors.

Pixie is licensed under the [Apache License 2.0](LICENSE). Optional
third-party benchmark and backend integrations retain their own licenses.
