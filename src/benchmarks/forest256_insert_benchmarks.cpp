#include <benchmark/benchmark.h>
#include <pixie/tree/experimental/forest256_insert.h>

// TODO: Register one benchmark per insertion kernel after the scalar reference
// implementation and shared input fixtures are available. Keep setup and
// correctness checks outside the timed region.
