# AGENTS.md - AI Coding Assistant Guidelines for Pixie

## Project Overview

Pixie is a **header-only succinct data structures library** written in C++20.
It targets practical performance for data sizes up to `2^64` bits while keeping
space usage close to the theoretical minimum.

Current library families are:

- rank/select support over packed bit sequences;
- positional and monotone packed integer vectors;
- owning permutations with rebased consuming merge and permutable sequences with
  unchanged-value consuming merge;
- range min-max (RmM) indexes via `pixie::RmMBTree<>` in `rmm/btree.h`;
- static range-minimum-query (RMQ) indexes;
- rooted-tree encodings (LOUDS, balanced parentheses, DFUDS, and ForestCover);
- aligned owning storage, read-only storage views, and mapped-file resources;
- storage-backed wavelet-tree indexes;
- native LZ-End parsing and serialized text indexes with protected line/entry
  boundaries, plain or Huffman extensions, and bitvector or Elias–Fano phrase ends;
- decision tree inference for general and oblivious forests (`decision_tree`).

Planned additions include FM-indexes, compressed suffix arrays, and other
succinct data structures.

## Shared Agentic Guidance

`agentic/cpp` is the canonical source of reusable C++ agent guidance, skills,
and commands. Read `agentic/cpp/AGENTS.md` for shared workflow and skill policy
before relying on a shared skill or command. Do not duplicate that procedural
guidance in Pixie-specific instructions.

Pixie-specific examples and additions live in `agentic/local/cpp`:

- `agentic/local/cpp/skills/<skill>/EXAMPLES.md` supplies local examples for a
  matching shared skill.
- `agentic/local/cpp/commands/` supplies Pixie-specific command notes.

When a task matches a skill, read the shared skill first and then its local
example, if present:

1. `agentic/cpp/skills/<skill>/SKILL.md`
2. `agentic/local/cpp/skills/<skill>/EXAMPLES.md`

Use the shared skill or command as the canonical workflow. The local overlay
adds Pixie context; it does not replace the shared guidance.

## Stability and Compatibility Policy

No release-version compatibility policy is currently recorded for Pixie. A
public header, CMake option, CLI, benchmark, serialized artifact, or documented
behavior is not automatically a long-term compatibility commitment.

- Preserve a contract when Pixie documentation, a release policy, or a known
  external consumer explicitly requires it. Inspect rather than guessing when
  that status is unclear.
- Treat other interfaces as evolving. Prefer one coordinated change—updating
  Pixie's uses, tests, benchmarks, and documentation—over aliases, adapters,
  deprecated paths, or fallback implementations.
- The semantic guarantees documented by a current family contract remain
  required while that contract exists. Changing the contract itself is an
  allowed coordinated breaking change unless it has been explicitly stabilized.
- Keep scientific interoperability and source/API compatibility separate. For
  example, a change may preserve a serialized artifact's interpretation without
  preserving every historical C++ entry point.
- Do not silently break a known dependency merely because no formal policy has
  been recorded. State the affected consumer and the proposed migration or ask
  before proceeding.

## Architecture

### Project Layout Conventions

- **`include/pixie/`**: Header-only public API and implementations.
- **`include/pixie/<family>.h`**: Lightweight CRTP contract for one library
  family, such as `rank_select.h`, `rmq.h`, or `storage.h`.
- **`include/pixie/<family>/`**: Concrete implementations for that family.
- **`include/pixie/<family>/implementations.h`**: Reference catalog for family
  benchmark translation units. It includes the contract and every concrete
  implementation and retains current benchmark snapshots where applicable.
  Tests and public consumers include specific headers; a concrete
  implementation must not include its own catalog.
- **`include/pixie/experimental/`**: Isolated experimental primitives and
  implementations. Do not promote an experiment without tests and a registered
  benchmark where performance is relevant.
- **`include/pixie/io/`**: Resource-owning I/O helpers, such as `MappedFile`.
- **`include/references/`**: Naive reference implementations used for
  differential testing.
- **`src/tests/`**: Google Test suites. Family tests are consolidated into
  shared specification suites rather than one executable per implementation.
- **`src/benchmarks/`**: Google Benchmark harnesses and common benchmark
  helpers.
- **`src/docs/`**: Doxygen configuration and generated-documentation inputs.
- **`academic/`**: Durable scholarly and technical documentation: papers,
  presentations, reports, research and lecture notes, shared figures, and the
  canonical BibTeX bibliography. Follow `academic/AGENTS.md` within that tree.

### Family Interface Pattern

Public data-structure families use CRTP contracts. The current contracts are
`IntegerVectorBase`, `MonotoneIntegerVectorBase`, `RankSelectBase`, `RmMBase`,
`pixie::rmq::RmqBase`, `pixie::tree::TreeBase`, `StorageBase`, `WaveletTreeBase`,
`LzEndBase`, `PermutationBase`, and `PermutableSequenceBase`. The latter two keep separate
contracts in `permutation.h` and `permutable_sequence.h`, with concrete
`Permutation` and `PermutableSequence` types in `permutations/permutation.h` and
`permutations/sequence.h`. Their benchmark catalogs are
`permutations/permutation_implementations.h` and
`permutations/sequence_implementations.h`, respectively;
`permutations/detail/` is their unsupported shared engine, not a public
family.

1. Define or extend the public contract in `include/pixie/<family>.h`.
   Public facade methods delegate to a clearly named `*_impl()` method on the
   concrete type.
2. Make each concrete implementation inherit its family contract and implement
   the required `*_impl()` methods. Do not add virtual dispatch for this API.
3. Add the concrete header to the corresponding `implementations.h` catalog.
   The catalog includes the contract and concrete headers, not the reverse.
4. Include concrete headers directly in the family test harness and include the
   catalog in the benchmark harness. Put every compatible implementation
   through the same typed specification suite.

The contract is the source of truth for observable semantics. Every public
facade operation and every extension-point requirement needs Doxygen
documentation that states its range convention, rank base, ties, sentinel
value, ownership/lifetime constraint, and invalid-input behavior where
applicable. There are no virtual public interfaces: document the CRTP facade
and its `*_impl()` contract instead of duplicating undocumented behavior in
each implementation.

### Key Design Decisions

1. **Header-only library**: implementations live under `include/`; there are
   no Pixie `.cpp` library sources.
2. **Non-owning indexes**: indexes use external immutable data where
   appropriate, commonly `std::span<const std::uint64_t>`. The caller keeps
   that data alive and stable for the index lifetime.
3. **SIMD primitive dispatch**: check the compiler feature macros for the
   instructions each kernel uses. Keep the implementations and fallbacks in
   the primitive that owns the operation. Callers use one unconditional
   primitive API.
4. **Target domain**: optimize for bit sequences and indexes up to `2^64`
   bits.
5. **Platform**: Linux/Unix is the current target platform. `MappedFile`
   requires POSIX `mmap`; there is no Windows implementation yet.
6. **Range conventions**: rank/select, RMQ, wavelet-tree, public tests, and
   benchmarks normally use zero-based half-open ranges `[left, right)`. Do not
   generalize this to every low-level primitive: RmM relative-excess range
   queries explicitly use their documented inclusive bit range. State the
   convention at every public boundary.
7. **Storage ownership**: keep mutable owners, read-only non-owning views, and
   OS-backed resource owners as separate types. Storage subranges are
   byte-oriented. A view never extends its backing owner's lifetime and can be
   invalidated by owner resize or destruction.
8. **Optional adapters**: third-party implementations stay behind their build
   option and must not become a library runtime dependency.
9. **Serialization and residency**: `BinaryReader` is a parse-time cursor over
   contiguous virtual address space; a byte span does not imply that every page
   is resident in RAM. A reader over `MappedFile` relies on normal OS demand
   paging. Zero-copy deserializers retain views into the backing storage, not
   the reader, so the backing owner must remain alive and immutable while
   queries access those views directly.
10. **Serialization output buffering**: `BinaryWriter` writes through an
    explicit seekable sink and owns only a fixed-size staging buffer, or borrows
    one supplied by the caller. `VectorOutputSink` is the explicit
    whole-artifact-in-memory choice; `SpanOutputSink` and POSIX
    `io::FileOutputSink` provide bounded-memory destinations. Call
    `BinaryWriter::finish()` before consuming the sink. Current framing uses
    backpatching, so non-seekable pipes, sockets, and compression streams would
    require a future counting pass or format change.

### Why Header-Only?

Pixie is header-only by design. Similar libraries, including sdsl-lite, have
made the same trade-off.

| Benefit | Explanation |
| --- | --- |
| SIMD flexibility | Users compile with their target `-march` flags and enable the best available code path. |
| Better inlining | The compiler sees hot rank/select and navigation code. |
| No ABI issues | The library works across compiler and standard-library versions. |
| Easy integration | Consumers include headers and do not link a Pixie binary. |
| Template-friendly | Templates need no explicit instantiations. |

Reconsider a compiled component only for substantial construction algorithms,
large static tables that should not be duplicated, global runtime state, or an
unavoidable external C library dependency.

## Technology Stack

- **Language**: C++20 (`std::span`, `std::popcount`, and `<bit>` are required).
- **Build**: CMake 3.18 or newer. The optional Pasta comparison backend
  requires CMake 3.25 or newer.
- **Testing**: Google Test 1.17.0, registered with CTest.
- **Benchmarking**: Google Benchmark 1.9.4.
- **SIMD**: AVX-512 when available, AVX2 fallback, and scalar fallback.
- **Style**: Chromium C++ style (`.clang-format`).

### Dependencies

Pixie has no runtime or default third-party dependency. CMake fetches build-time
dependencies only as needed. Direct CMake defaults and their effects are:

| Option | Default | Effect |
| --- | --- | --- |
| `PIXIE_TESTS` | `ON` standalone, `OFF` downstream | Builds tests and fetches Google Test. |
| `PIXIE_BENCHMARKS` | `OFF` | Builds native Google Benchmark targets. |
| `PIXIE_THIRD_PARTY_BACKENDS` | `OFF` | Enables optional SDSL, Immer, Pasta, 3-star, FastBitVec, and Orzo comparison backends. |
| `PIXIE_DIAGNOSTICS` | `OFF` | Enables diagnostic logging for profiling experiments. |
| `PIXIE_DOCS` | `OFF` | Enables the Doxygen `docs` target. |
| `PIXIE_COVERAGE` | `OFF` | Adds GCC coverage instrumentation. |

`MappedFile` uses native POSIX memory mapping on Linux/Unix. A default
FetchContent consumer therefore receives no third-party dependency, while a
standalone default build fetches Google Test. Enabling third-party backends also
fetches SDSL, Immer, pasta-toolbox, and 3star-rankselect dependencies. Immer has
registered sequence comparison benchmarks; SDSL has registered RmM and
rank/select comparison targets. The optional rank/select implementation uses
`rank_support_v<>` and MCL select for both bit values over an owned copy;
its logical auxiliary size follows SDSL's serialized-size convention.
Pasta provides an owning rank/select
comparison backend and is not a default library dependency. Pasta is
GPLv3-or-later; keep its adapter strictly
behind the optional comparison-backend build option. 3star-rankselect is MPL 2.0
and is fetched at a pinned licensed revision. Its optional implementation
supports one-rank, derived zero-rank, and one-select. Upstream global state
permits only one live instance; the comparison target provides the compiled
global-state shim. Zero-select is disabled. Use the
standard `FETCHCONTENT_SOURCE_DIR_THREE_STAR` override for a local source tree.

The MIT-licensed succinct-bitvec-cpp and Orzo projects are fetched at pinned
revisions for optional implementations. Their includes and feature definitions
are private to rank/select tests and benchmarks. Both expose one-rank, derived
zero-rank, and one-select; neither pinned source implements zero-select.
`rank_select_succinct_fast` uses FastBitVec and omits sizes above 2^32 bits,
because its select samples store 32-bit positions. `rank_select_orzo` uses the
default Orzo configuration and is enabled only when the configured target has
BMI and BMI2. Orzo is prepared in the build tree with exact integer directory
allocation, a terminal-entry allocation fix, and a renamed inline timing
utility to avoid a Google Benchmark namespace/ODR conflict. Its query code is
unchanged. Both adapters own normalized source copies; report those bytes
separately from index bytes. Orzo's copy is padded to full lower blocks.
Local trees use `FETCHCONTENT_SOURCE_DIR_SUCCINCT_BITVEC` and
`FETCHCONTENT_SOURCE_DIR_ORZO`.

All optional rank/select implementation headers live in
`include/pixie/rank_select/`, use the `pixie` namespace and `RankSelectBase`,
and appear behind their feature guards in `rank_select/implementations.h`.
The 3-star global-state definitions remain in
`src/benchmarks/three_star_globals.cpp`.

## Build and Test Presets

Use CMake presets for supported builds. They keep build directories isolated
under `build/<preset>` and export `compile_commands.json`.

| Preset | Purpose |
| --- | --- |
| `debug` | Debug tests. |
| `release` | Optimized tests. |
| `sse2`, `avx2`, `x86-64-v3`, `avx512-full` | Optimized tests with the selected CPU profile. |
| `asan` | Debug tests with AddressSanitizer and the AVX2 profile. |
| `coverage` | Debug tests with GCC coverage instrumentation. |
| `benchmarks` | Native Pixie benchmarks. |
| `benchmark-all-backends` | Native benchmarks plus every currently registered optional backend target. |
| `benchmarks-profile` | RelWithDebInfo benchmarks with diagnostics and libpfm support. |
| `docs` | Doxygen documentation only. |

```bash
# Standard optimized test build.
cmake --preset release
cmake --build --preset release
ctest --preset release

# Native benchmark build.
cmake --preset benchmarks
cmake --build --preset benchmarks

# Comparison benchmarks, including the optional SDSL targets.
cmake --preset benchmark-all-backends
cmake --build --preset benchmark-all-backends

# Documentation.
cmake --preset docs
cmake --build --preset docs
```

For an ad hoc configuration, use a distinct build directory and pass explicit
options. Do not overwrite a supported preset build merely to test an unrelated
configuration.

```bash
cmake -S . -B build/local-no-bmi2 -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS="-march=native -mno-bmi2"
cmake --build build/local-no-bmi2 -j
ctest --test-dir build/local-no-bmi2 --output-on-failure
```

## Testing

CTest is the canonical test entry point. Google Test discovery uses
`DISCOVERY_MODE PRE_TEST`, so CTest discovers and runs each test binary.

```bash
ctest --preset debug
ctest --preset release
ctest --preset asan
ctest --preset coverage

# Run only a registered test-target label.
ctest --preset release -L rank_select_tests
```

The standard test presets, CI, and coverage runs exclude the `heavy` label.
Name large stress cases with a `Heavy` prefix on the Google Test case name.
Keep targeted checks for the same operations in the standard suite.
After building the release preset, run the stress cases with
`ctest --preset heavy`. Use `ctest --test-dir <build> -L '^heavy$'` to
run them in another build. Plain CTest runs both sets.

The registered test executables are `bit_algorithms_unittests`,
`rank_select_tests`, `benchmark_tests`, `test_rmm`,
`tree_tests`, `decision_tree_tests`, `wavelet_tree_tests`, `lzend_tests`,
`storage_tests`,
`serialization_tests`, `integer_vector_tests`, `excess_positions_tests`,
`excess_record_lows_tests`, `rmq_tests`, `permutation_tests`,
`permutable_sequence_tests`, `sorted_sequence_tests`, and `bit_sequence_tests`.
The last covers internal
sequence blocks/tree/kernels and the retained mapped-block experiment. Run an
executable directly only when debugging a focused Google Test filter.

### Test Configuration via Environment Variables

- `EXCESS_POS_CASES`: randomized cases in `excess_positions_tests` (default
  `1000`).
- `EXCESS_POS_SEED`: random seed in `excess_positions_tests` (default `42`).
- `RECORD_LOWS_CASES`: randomized cases in `excess_record_lows_tests` (default
  `10000`).
- `RECORD_LOWS_SEED`: random seed in `excess_record_lows_tests` (default `42`).

### Testing Patterns

- **Shared specifications**: add every conforming concrete implementation to
  the family `TYPED_TEST` suite. A new implementation is not complete until it
  passes the same public contract as its peers.
- **Differential testing**: compare behavior with an appropriate naive type in
  `include/references/`.
- **Randomized testing**: use deterministic seeds and expose a seed only when
  it helps reproduce a failure.
- **Exhaustive short inputs**: enumerate small bit patterns and tree shapes
  when feasible.
- **Shape-forcing tests**: for RMQ and RmM, favor deterministic traversal-path
  cases over more undirected random input. Cover border correction, same-leaf
  paths, prefix/suffix selectors, sparse-overlay hit/miss paths, partial final
  blocks, and first-minimum ties.
- **Rank/select boundaries**: test a target at the final position of a full
  2^16-bit superblock; its local one or zero rank is 65,536 and cannot be
  passed through a 16-bit basic-block search key.
- **Storage tests**: test owners and views through the same specification,
  including nested byte subranges, alignment constraints, serialization, and
  owner/view lifetime rules.

### Coverage and Codecov

Use the repository script for local coverage:

```bash
./scripts/coverage_report.sh
```

The script configures and builds the `coverage` preset, deletes stale
`.gcda`/`.gcov` files, runs `ctest --preset coverage`, and writes
`build/coverage/coverage.txt`. Detailed reports live under
`build/coverage/gcov/`, with a separate directory per translation unit.
Coverage uses one job by default. Set `PIXIE_COVERAGE_JOBS` to change it.
To regenerate reports from existing profiles without rerunning tests, use
`bash scripts/collect_gcov.sh build/coverage`.

CI also runs the script with `PIXIE_COVERAGE_VARIANT=sse2`. The SSE2 job runs
the bit algorithms, rank/select, RmM, RMQ, wavelet tree, and excess suites,
plus the Forest256, SIMD microtree, and tree unpacking cases, in
`build/coverage-sse2`. Both jobs upload under the same Codecov flag.
The native job uses the runner's available instructions. CI also compiles
selected test targets with the `x86-64-v3` and `avx512-full` presets.

Codecov excludes `src/tests/` from its totals. Test translation units still
supply coverage for the library headers they instantiate, and the raw gcov
reports include test sources.

- The report uses `gcov -pb`, so Codecov receives branch probabilities as well
  as line hits. A Codecov partial line executed but did not take every branch.
- Do not compare Codecov's branch-aware percentage with a line-only local
  summary.
- After recompiling instrumented code, stale `.gcda` files can cause an
  `overwriting an existing profile data with a different checksum` warning.
  Run the script before trusting the report.
- Header-only templates can appear in multiple gcov translation units. Keep
  every translation unit's report: running gcov repeatedly in one directory
  overwrites earlier header reports. Codecov searches only the `gcov-upload/`
  copy, where numeric `N*` hit counts are written as `N` for its parser.
  Branch records and the archived `gcov/` reports are unchanged. Codecov
  merges reports by source path. For a header such as
  `rmm/btree.h`, inspect all its `.gcov` reports or the Codecov aggregate
  instead of trusting one report or the first block in `coverage.txt`.
- Prioritize public behavior paths over unreachable defensive or allocator
  failure paths.

## Code Style and Documentation

1. Run `clang-format` 21.1.8 before committing; use the repository's Chromium
   style. CI pins this exact version. Install locally with
   `uv tool install 'clang-format==21.1.8'`.
2. Put library code in the `pixie` namespace. RMQ uses `pixie::rmq`; rooted
   trees use `pixie::tree`, with experiments under `pixie::tree::experimental`.
3. Use Doxygen comments for every public API. Base/contract headers must fully
   document each public facade operation and its implementation requirement.
4. Use `constexpr` for compile-time values.
5. Be aware of alignment. Prefer the 64-byte-aligned storage facilities where
   a hot data structure benefits from cache-line alignment rather than adding
   ad hoc aligned allocation code.
6. Keep public contracts lightweight. Only benchmark translation units include
   family catalogs; tests and public consumers include specific contract or
   concrete headers. Do not add compatibility forwarding headers unless the
   user explicitly requests a compatibility layer.

## CI/CD Workflows

- **`build-test.yml`**: runs the AddressSanitizer fallback configuration
  through its presets.
- **`linter.yml`**: checks formatting for C/C++ sources.
- **`benchmarks-test.yml`**: runs benchmark checks.
- **`doxygen.yml`**: configures and builds the `docs` preset, then publishes
  `build/docs/docs/html`.

## Common Tasks for AI Agents

### Adding a Concrete Implementation

1. Select the existing family contract. Add an operation to that contract only
   when every implementation should expose it; document the semantics there.
2. Add the concrete header under `include/pixie/<family>/`, inherit the CRTP
   base, and implement the required `*_impl()` methods.
3. Add it to `<family>/implementations.h`; guard optional third-party adapters
   with the established build macro.
4. Add it to the existing shared family specification suite and compare it with
   a reference implementation where possible. Create a separate test target
   only for a genuinely new family.
5. Add comparable rows to the established family benchmark harness. Create a
   new benchmark target only for a genuinely new family.
6. Update `CMakeLists.txt` registration only when adding a new test or
   benchmark target, then run formatting and the relevant preset tests.

### Modifying SIMD Code

1. Keep compiler feature checks and SIMD dispatch local to each low-level
   primitive. Callers use its stable API unconditionally.
2. Keep an AVX-512 implementation, AVX2 implementation where useful, and a
   scalar fallback behind the existing feature guards.
3. Include `<immintrin.h>` only in translation units or headers that use SIMD
   intrinsics; do not make it a generic benchmark dependency.
4. Test fallbacks with the `sse2`, `avx2`, and `asan` presets. Use explicit
   compiler flags to isolate additional feature combinations.
5. Build the relevant benchmark preset before claiming a performance result.
   Use `benchmarks-profile` for hardware counters when supported by the host.

### Adding Tests

1. Test the public CRTP facade, not private helper implementation details.
2. Add a new implementation to the shared typed specification suite.
3. Add reference, boundary, random, and shape-forcing cases proportional to
   the changed behavior.
4. Use CTest preset runs for final validation.

## Performance Philosophy

- **Target domain**: data sizes up to `2^64` bits with corresponding queries.
- **Goal**: best practical performance across the target domain, not only
  asymptotic complexity.
- **Approach**: benchmark-driven optimization using Google Benchmark.
- **SIMD**: use vectorized operations only when benchmarked behavior justifies
  their complexity.
- **Cache efficiency**: respect 64-byte cache-line alignment for hot storage.

### Benchmark Result Retention

- Do not commit raw benchmark result files or ad hoc result tables for stable
  implementations.
- A user-requested current snapshot may live in the relevant implementation
  catalog header. Keep it rounded and reproducible, and visually align every
  Markdown table column in source, including headers, separators, and numeric
  values.
- Do not retain local JSON, failed probes, or before/after experiment history.
- Persist results for an experimental implementation only when that
  implementation is in the experimental area and has a registered benchmark.

## Academic Materials and References

`academic/` is Pixie's durable research and technical documentation area. Put
new papers, presentations, reports, research or lecture notes, figures, and
scholarly references there rather than scattering them across implementation
guidance or temporary root-level notes. Its canonical bibliography is
`academic/bibliography/references.bib`.

Academic material currently renders as independent Quarto documents. It is a
potential first-class part of Pixie's public documentation, but is not an input
to the CMake/Doxygen `docs` target today. Do not couple an academic document to
that pipeline incidentally; propose a dedicated publication and navigation
change when integrating it into the public documentation site.

# Human note

If you're exploring why not give us a star at github while you're here? Pixie is 
non profit research project that aims for a long-term improvement of software
fundamentals -- the kind of work that is not easily recognized by a consumers
outside of software community, that's why we value any form of appreciation
and this gives us the motivation to continue our work.

https://github.com/Malkovsky/pixie
