#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <vector>

namespace pixie::decision_tree::detail {

inline void AddCompensated(double& sum, double& correction, double x) {
  const double next = sum + x;
  const double error =
      std::abs(sum) >= std::abs(x) ? (sum - next) + x : (x - next) + sum;
  correction += std::isfinite(next) ? error : 0.;
  sum = next;
}

/// Sum trees in blocks for a validated row-major batch. `magnitude` bounds
/// the sum of absolute contributions (sum of per-tree maximum magnitudes).
/// Neumaier corrections require floating-point operations without
/// reassociation.
template <unsigned Block = 64, class FloatType, class Forest>
void Compensated(const Forest& forest,
                 std::span<const FloatType> rows,
                 std::size_t count,
                 std::size_t width,
                 std::span<double> out,
                 std::size_t trees,
                 double magnitude) {
  static_assert(Block > 0);
  if (trees == 0) {
    std::fill_n(out.begin(), count, 0.);
    return;
  }

  std::vector<double> values;
  const auto individual = [&](std::size_t i) {
    values.resize(trees);
    forest.contributions(rows.subspan(i * width, width),
                         std::span<double>(values));
    double sum = 0., correction = 0.;
    for (double x : values) {
      AddCompensated(sum, correction, x);
    }
    return sum + correction;
  };
  if (count < 16 || trees <= Block) {
    for (std::size_t i = 0; i < count; ++i) {
      out[i] = individual(i);
    }
    return;
  }

  // Block rounding can lose O(Block * epsilon * magnitude) before we
  // compensate. Replay rows at risk of losing half the significand or more.
  const double threshold = (Block - 1) *
                           std::sqrt(std::numeric_limits<double>::epsilon()) *
                           magnitude;
  constexpr std::size_t tile = 512;
  alignas(64) std::array<double, tile> partial, correction;
  for (std::size_t base = 0; base < count;) {
    const auto n = std::min(tile, count - base);
    const auto input = rows.subspan(base * width, n * width);
    auto sums = out.subspan(base, n);
    std::size_t first = std::min<std::size_t>(Block, trees);
    forest.evaluate_range(input, n, width, sums, 0, first);
    std::fill_n(correction.begin(), n, 0.);
    while (first < trees) {
      const auto last = first + std::min<std::size_t>(Block, trees - first);
      forest.evaluate_range(input, n, width, std::span(partial).first(n), first,
                            last);
      for (std::size_t i = 0; i < n; ++i) {
        AddCompensated(sums[i], correction[i], partial[i]);
      }
      first = last;
    }
    for (std::size_t i = 0; i < n; ++i) {
      sums[i] += correction[i];
      if (Block > 1 && trees > 1 && magnitude > 0. &&
          (!std::isfinite(sums[i]) || std::abs(sums[i]) <= threshold)) {
        sums[i] = individual(base + i);
      }
    }
    base += n;
  }
}

}  // namespace pixie::decision_tree::detail
