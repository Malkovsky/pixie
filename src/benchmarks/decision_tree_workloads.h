#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <queue>
#include <random>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "pixie/decision_tree/implementations.h"

namespace pixie::decision_tree::workloads {

enum class Growth { Depth, Leaf, Skew, Gated };
enum class Input { Random, Clustered, Shifted };

struct Profile {
  const char* name;
  unsigned trees, leaves, width;
  Growth growth;
  unsigned categorical, sampled, hot_percent;
  Input input = Input::Random;
  unsigned min_leaves = 0;
};

inline constexpr Profile profiles[] = {
    {"taxi", 100, 31, 8, Growth::Leaf, 0, 6, 60},
    {"airline", 100, 31, 6, Growth::Depth, 3, 5, 35},
    {"mtpl", 1000, 31, 16, Growth::Gated, 8, 10, 50},
    {"medium", 500, 63, 28, Growth::Leaf, 7, 14, 45},
    {"large", 1000, 255, 32, Growth::Depth, 4, 24, 25},
    {"wide", 500, 255, 1024, Growth::Leaf, 64, 96, 5},
    {"irregular", 256, 1023, 64, Growth::Skew, 8, 24, 60},
    {"categorical", 128, 127, 32, Growth::Leaf, 28, 20, 35},
    {"deep", 32, 4095, 64, Growth::Skew, 0, 32, 25},
    {"heterogeneous", 500, 512, 64, Growth::Leaf, 16, 20, 40, Input::Random, 8},
    {"medium_clustered", 500, 63, 28, Growth::Leaf, 7, 14, 45,
     Input::Clustered},
    {"medium_shifted", 500, 63, 28, Growth::Leaf, 7, 14, 45, Input::Shifted},
};

template <class T, class Fixture>
void Generate(const Profile& p, Fixture& data) {
  data.n = 2048;
  data.w = p.width;
  const unsigned seed = 7919 * p.width + p.leaves;
  auto domain = [&](unsigned f) {
    if (f < p.width - p.categorical) {
      return 0u;
    }
    if (p.growth == Growth::Gated) {
      return 4u << (f % 3);
    }
    if (p.categorical > p.width / 2) {
      return 16u << (f % 9);
    }
    return 4u << (f % 7);
  };
  // Use sparse category IDs in some columns of larger profiles.
  auto stride = [&](unsigned f) {
    return p.leaves > 32 && f % 3 == 0 ? 37u : 1u;
  };

  // Shared latent factor plus per-column noise. Quantization lets trees
  // reuse cuts and makes strict comparisons observable on unseen rows.
  auto population = [&](std::vector<T>& rows, unsigned n, unsigned stream,
                        Input input) {
    std::mt19937 rng(seed + stream);
    std::vector<unsigned> factors(n);
    for (auto& x : factors) {
      x = rng() % 256;
    }
    // Counting sort by factor without changing the noise drawn for each row.
    unsigned offsets[257]{};
    if (input == Input::Clustered) {
      for (auto x : factors) {
        ++offsets[x + 1];
      }
      std::partial_sum(offsets, offsets + 257, offsets);
    }
    const auto base = rows.size();
    rows.resize(base + n * p.width);
    for (unsigned i = 0; i < n; ++i) {
      unsigned factor = factors[i];
      const unsigned dest = input == Input::Clustered ? offsets[factor]++ : i;
      if (input == Input::Shifted) {
        factor = 144 + factor * 7 / 16;
      }
      for (unsigned f = 0; f < p.width; ++f) {
        const unsigned r = rng();
        const unsigned x = (factor * 16 + (r % 4096)) / 2;
        T& value = rows[base + dest * p.width + f];
        value = domain(f) ? (x * domain(f) / 4096) * stride(f)
                          : x / (p.growth == Growth::Gated ? 256 : 16);
        if (r >> 25 == 0) {
          value = std::numeric_limits<T>::quiet_NaN();
        }
        if (p.growth == Growth::Gated && !f) {
          value = r % 1000;
        }
      }
    }
  };
  population(data.rows, 1024, 1, Input::Random);
  population(data.rows, 1024, 2, p.input);
  std::vector<T> train;
  const unsigned count = std::max(2048u, 8 * p.leaves);
  population(train, count, 3, Input::Random);

  struct Node {
    unsigned priority;
    std::span<unsigned> rows;
    std::int32_t* link;
    bool operator<(const Node& other) const {
      return priority < other.priority;
    }
  };
  std::vector<unsigned> ids(count), features(p.width);
  data.trees.reserve(p.trees);
  for (unsigned t = 0; t < p.trees; ++t) {
    std::mt19937 rng(seed + 4 + t);
    const unsigned leaves =
        p.min_leaves ? p.min_leaves + rng() % (p.leaves - p.min_leaves + 1)
                     : p.leaves;
    auto& tree = data.trees.emplace_back();
    tree.reserve(leaves - 1);  // Keep child links stable.
    std::iota(ids.begin(), ids.end(), 0);
    std::iota(features.begin(), features.end(), 0);
    // Keep two common predictors and subsample the rest per tree.
    std::shuffle(features.begin() + 2, features.end(), rng);
    std::priority_queue<Node> pending;
    std::int32_t root = ~0;
    pending.push({0, ids, &root});
    unsigned fifo = ~0u;
    while (tree.size() < leaves - 1) {
      if (pending.empty()) {
        throw std::logic_error("Insufficient distinct training rows");
      }
      const auto [priority, rows, link] = pending.top();
      pending.pop();
      const bool gate = p.growth == Growth::Gated && tree.size() < 2;
      for (unsigned attempt = 0; attempt < 16; ++attempt) {
        const unsigned pool = rng() % 100 < p.hot_percent ? 2 : p.sampled;
        const unsigned f = gate ? 0 : features[rng() % pool];
        auto value = [&](unsigned i) { return train[i * p.width + f]; };
        auto draw = [&] { return value(rows[rng() % rows.size()]); };
        T cut = draw();
        if (!std::isfinite(cut)) {
          continue;
        }
        if (gate) {
          // Two early exits leave only the upper tail for detailed scoring.
          cut = tree.empty() ? 689 : 929;
        } else if (!domain(f) && p.growth != Growth::Skew) {
          T a = draw(), b = draw();
          if (!std::isfinite(a) || !std::isfinite(b)) {
            continue;
          }
          cut = std::clamp(cut, std::min(a, b), std::max(a, b));
        }
        const auto id = static_cast<std::int32_t>(tree.size());
        detail::MixedSplit<T> node{{f, cut, *link, ~(id + 1),
                                    !gate && rng() % 4 == 0, bool(rng() % 2)},
                                   {}};
        const auto& s = node.split;
        const unsigned size = domain(f);
        const unsigned length = size ? 1 + rng() % (size - 1) : 0;
        const unsigned start = static_cast<unsigned>(cut) / stride(f);
        auto mid = std::partition(rows.begin(), rows.end(), [&](unsigned i) {
          const T x = value(i);
          if (std::isnan(x)) {
            return !size && !s.nan_right;
          }
          if (size) {
            return (static_cast<unsigned>(x) / stride(f) + size - start) %
                       size <
                   length;
          }
          return s.strict ? x < cut : x <= cut;
        });
        if (mid == rows.begin() || mid == rows.end()) {
          continue;
        }
        for (unsigned j = 0; j < length; ++j) {
          node.categories.push_back((start + j) % size * stride(f));
        }
        *link = id;
        auto& split = tree.emplace_back(std::move(node)).split;
        auto enqueue = [&](std::span<unsigned> part, std::int32_t& child) {
          if (part.size() < 2) {
            return;
          }
          unsigned rank = p.growth == Growth::Depth
                              ? fifo--
                              : part.size() * (1 + rng() % 32);
          pending.push({rank, part, &child});
        };
        if (!gate) {
          enqueue({rows.begin(), mid}, split.left);
        }
        enqueue({mid, rows.end()}, split.right);
        break;
      }
    }
  }
}

}  // namespace pixie::decision_tree::workloads
