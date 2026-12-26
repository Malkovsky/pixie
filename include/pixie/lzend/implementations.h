#pragma once

/**
 * @file implementations.h
 * @brief All LZ-End implementations provided by Pixie.
 *
 * - `SimpleLzEnd<Symbol, Index>`: self-contained native parser using a
 *   byte-linear SA-IS suffix array, Kasai LCP, HybridBTree RMQ, and a
 *   fixed-universe predecessor map, with phrase-backed random range
 *   extraction.
 * - `LzEnd<Symbol, Index>`: owning serialized representation with succinct
 *   bitvector or Elias–Fano phrase boundaries, packed sources, and selectable
 *   plain or Huffman wavelet-tree extensions (LzEndEncodingOptions).
 * - `LzEndView<Symbol, Index>`: zero-copy read-only view of that artifact.
 *
 * Benchmark results and methodology:
 * [LZ-End MVP benchmarks](../../../src/docs/lzend_benchmark_results.md).
 */

#include <pixie/lzend.h>
#include <pixie/lzend/index.h>
#include <pixie/lzend/simple.h>
