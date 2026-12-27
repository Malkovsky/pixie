#pragma once

/**
 * @file implementations.h
 * @brief All integer-vector implementations provided by Pixie.
 *
 * - `EliasFanoIntegerVector` / `EliasFanoIntegerVectorView`: succinct monotone
 * integers.
 * - `PackedIntegerVector`: owning runtime-width packed integers.
 * - `PackedIntegerVectorView`: zero-copy packed-integer view.
 * - `PackedMonotoneIntegerVector`: owning validated monotone packed integers.
 * - `PackedMonotoneIntegerVectorView`: zero-copy monotone packed-integer view.
 *
 * Benchmark results and methodology:
 * [LZ-End MVP benchmarks](../../../src/docs/lzend_benchmark_results.md).
 */

#include <pixie/integer_vector.h>
#include <pixie/integer_vector/elias_fano.h>
#include <pixie/integer_vector/monotone.h>
#include <pixie/integer_vector/packed.h>
#include <pixie/integer_vector/packed_monotone.h>
