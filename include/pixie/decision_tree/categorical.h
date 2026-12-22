#pragma once

#include <cstring>
#include <map>

#include "pixie/decision_tree/category_plan.h"
#include "pixie/decision_tree/interleaved.h"
#include "pixie/decision_tree/tiled.h"

namespace pixie::decision_tree {

/// Empty categories means a numerical split. Otherwise left is membership
/// in categories, ignoring threshold, strict and nan_right. Nonfinite values,
/// negative IDs and unknown IDs go right. Finite inputs truncate toward zero.
template <class T>
struct MixedSplit {
  NumericSplit<T> split;
  std::vector<std::uint32_t> categories;
};

/// Experimental four-level mixed tiles. Bits=24/56 stores a byte base and
/// bitmap, 32/64 uses the entire float/double lane at base zero. Bits=0
/// transposes predicate answers instead: each node tests one bit in a word
/// prepared per row. All variants use byte indices into the prepared row.
template <class T, unsigned Bits = sizeof(T) * 8 - 8>
class CategoricalForest {
  static constexpr unsigned width = sizeof(T) * 8;
  static_assert(Bits == 0 || Bits == width || Bits == width - 8);
  using Tree = TiledTree<T, sizeof(T) == 4 ? 96 : 160>;
  using Word = typename Tree::Word;
  struct Table {
    unsigned source, count;
    std::vector<std::conditional_t<Bits == 0, Word, std::uint16_t>> data;
  };
  std::vector<Table> tables_;
  std::vector<unsigned> numeric_;
  InterleavedForest<Tree> forest_{
      std::span<const std::vector<NumericSplit<T>>>{}};
  std::size_t input_width_ = 0;
  unsigned expanded_ = 0;

 public:
  /// Copies trees with the same topology rules as TiledTree. Category IDs
  /// must fit uint16_t. Throws invalid_argument for malformed input,
  /// length_error if feature or bitmap capacity is exceeded, runtime_error
  /// if the heuristic cannot fit the per-feature permutation budget.
  explicit CategoricalForest(std::span<const std::vector<MixedSplit<T>>> trees,
                             unsigned budget = 256) {
    struct Group {
      std::vector<std::vector<std::uint32_t>> sets;
      std::vector<std::pair<std::size_t, std::size_t>> nodes;
    };
    std::map<unsigned, Group> groups;
    std::map<unsigned, unsigned> numbers;
    std::vector<std::vector<NumericSplit<T>>> splits(trees.size());
    std::vector<std::vector<Word>> predicates(trees.size());
    for (std::size_t t = 0; t < trees.size(); ++t) {
      predicates[t].resize(trees[t].size());
      for (const auto& [node, set] : trees[t]) {
        if (node.feature == UINT32_MAX) {
          throw std::invalid_argument("Invalid feature");
        }
        input_width_ = std::max(input_width_, std::size_t(node.feature) + 1);
        auto& s = splits[t].emplace_back(node);
        if (set.empty()) {
          auto [it, added] = numbers.emplace(node.feature, numbers.size());
          if (added) {
            numeric_.push_back(node.feature);
          }
          s.feature = it->second;
        } else {
          if (std::ranges::max(set) > 65535) {
            throw std::invalid_argument("Category ID exceeds 16 bits");
          }
          auto& g = groups[node.feature];
          g.sets.push_back(set);
          g.nodes.emplace_back(t, splits[t].size() - 1);
          s.threshold = 0;
        }
      }
    }
    if (numbers.size() > 256) {
      throw std::length_error("Too many numeric features");
    }
    expanded_ = numbers.size();
    for (auto& [source, g] : groups) {
      Table table{source, 0, {}};
      auto encode = [&](std::size_t i, unsigned column, Word mask) {
        auto [t, j] = g.nodes[i];
        splits[t][j].feature = expanded_ + column;
        predicates[t][j] = mask;
      };
      if constexpr (Bits) {
        CategoryPlan plan(g.sets, Bits, budget, Bits == width);
        table.count = plan.count;
        table.data.reserve(plan.translations.size() + table.count);
        table.data.assign(plan.translations.begin(), plan.translations.end());
        table.data.resize(table.data.size() + table.count, 256);
        for (std::size_t i = 0; i < g.sets.size(); ++i) {
          encode(i, plan.permutation[i],
                 Word(plan.bitmap[i]) | (Word(plan.base[i]) << (width - 8)));
        }
      } else {
        std::map<std::vector<std::uint32_t>, unsigned> unique;
        unsigned extent = 0;
        for (std::size_t i = 0; i < g.sets.size(); ++i) {
          auto& set = g.sets[i];
          std::ranges::sort(set);
          extent = std::max(extent, set.back() + 1);
          const unsigned id = unique.emplace(set, unique.size()).first->second;
          encode(i, id / width, Word{1} << (id % width));
        }
        // For a small universe transpose the other way: use one-hot
        // categories and let the predicate hold the entire accepted set.
        if (extent <= width) {
          table.count = 1;
          table.data.resize(extent + 1);
          for (unsigned c = 0; c < extent; ++c) {
            table.data[c] = Word{1} << c;
          }
          for (std::size_t i = 0; i < g.sets.size(); ++i) {
            Word mask = 0;
            for (auto c : g.sets[i]) {
              mask |= Word{1} << c;
            }
            encode(i, 0, mask);
          }
        } else {
          table.count = (unique.size() + width - 1) / width;
          if (table.count > 256 - expanded_) {
            throw std::length_error("Too many answer columns");
          }
          table.data.resize((extent + 1) * table.count);
          for (const auto& [set, id] : unique) {
            for (auto c : set) {
              table.data[c * table.count + id / width] |= Word{1}
                                                          << (id % width);
            }
          }
        }
      }
      if (table.count > 256 - expanded_) {
        throw std::length_error("Too many virtual features");
      }
      expanded_ += table.count;
      tables_.push_back(std::move(table));
    }
    for (std::size_t t = 0; t < trees.size(); ++t) {
      auto& ids = forest_.ids_;
      const auto offset = ids.size();
      ids.resize(offset + splits[t].size() + 1);
      forest_.trees_.push_back({Tree(splits[t], std::span(ids).subspan(offset),
                                     predicates[t], numeric_.size()),
                                offset});
    }
  }

  /// Number of numerical and virtual lanes after translation.
  unsigned expanded_width() const noexcept { return expanded_; }
  /// Owned buffer capacity including translations and leaf ID maps.
  std::size_t size_bytes() const noexcept {
    auto bytes = forest_.size_bytes() + numeric_.capacity() * sizeof(unsigned) +
                 tables_.capacity() * sizeof(Table);
    for (auto& table : tables_) {
      bytes += table.data.capacity() * sizeof(table.data.front());
    }
    return bytes;
  }
  /// Writes original leaf IDs in tree order. Throws invalid_argument for
  /// a short row or wrong output count. Neither span is retained.
  template <unsigned Group = 4>
  void evaluate(std::span<const T> row, std::span<std::uint32_t> out) const {
    static_assert(Group >= 1 && Group <= 32);
    if (row.size() < input_width_ || out.size() != forest_.trees_.size()) {
      throw std::invalid_argument("Invalid mixed forest spans");
    }
    alignas(64) T prepared[256];
    unsigned pos = 0;
    for (auto f : numeric_) {
      prepared[pos++] = row[f];
    }
    for (const auto& table : tables_) {
      const T value = row[table.source];
      const auto unknown = table.data.size() - table.count;
      const auto offset =
          value > T(-1) && value < T(65536)
              ? std::min(unknown, std::size_t(value) * table.count)
              : unknown;
      if constexpr (Bits) {
        for (unsigned i = 0; i < table.count; ++i) {
          prepared[pos + i] = std::bit_cast<T>(Word(table.data[offset + i]));
        }
      } else {
        std::memcpy(prepared + pos, table.data.data() + offset,
                    table.count * sizeof(T));
      }
      pos += table.count;
    }
    forest_.template traverse<Group>({prepared, pos}, out,
                                     [](const auto& tile, const auto& input) {
                                       return detail::match<Bits>(tile, input);
                                     });
  }
};
}  // namespace pixie::decision_tree
