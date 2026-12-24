#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "pixie/decision_tree.h"
#include "pixie/decision_tree/detail/compensation.h"
#include "pixie/decision_tree/detail/validate.h"

namespace pixie::decision_tree::detail {

/// Flat scalar program for trees outside the optimized kernels' domains.
template <class FloatType>
class CompactForest {
  struct Program {
    std::size_t root, values;
    std::uint32_t splits, output, count;
  };

  struct Instruction {
    std::uint32_t feature;
    std::int32_t left, right;
    Comparison comparison;
    MissingDirection missing;
    union {
      FloatType threshold;
      std::size_t set;
    };
  };

  struct Set {
    std::size_t start, count;
  };

  std::vector<Program> programs_;
  std::vector<Instruction> code_;
  std::vector<Set> sets_;
  std::vector<std::uint32_t> categories_;
  std::vector<double> values_;

  std::span<const std::uint32_t> categories(std::size_t index) const {
    const auto& set = sets_[index];
    return std::span(categories_).subspan(set.start, set.count);
  }

  bool goes_left(const Instruction& s, FloatType x) const {
    if (std::isnan(x)) {
      return s.missing == MissingDirection::Left;
    }
    if (s.comparison != Comparison::In) {
      return s.comparison == Comparison::Less ? x < s.threshold
                                              : x <= s.threshold;
    }
    const auto ids = categories(s.set);
    return x > -1 && x < 0x1p32 &&
           std::binary_search(ids.begin(), ids.end(),
                              static_cast<std::uint32_t>(x));
  }

  std::span<const double> select(const Program& tree,
                                 std::span<const FloatType> row) const {
    std::int32_t id = tree.splits ? 0 : leaf(0);
    while (id >= 0) {
      const auto& s = code_[tree.root + id];
      id = goes_left(s, row[s.feature]) ? s.left : s.right;
    }
    const auto offset = static_cast<std::size_t>(~id) * tree.count;
    return std::span(values_).subspan(tree.values + offset, tree.count);
  }

 public:
  /// The caller checks feature and output ranges, split tags and leaf shapes.
  CompactForest(std::span<const Tree<FloatType>> trees, bool fuse_weights) {
    programs_.reserve(trees.size());
    std::vector<NumericSplit<FloatType>> topology;
    for (const auto& tree : trees) {
      topology.clear();
      for (const auto& s : tree.splits) {
        // Membership has no numeric threshold to validate.
        topology.push_back(
            {s.feature,
             s.comparison == Comparison::In ? FloatType{} : s.threshold, s.left,
             s.right});
      }
      Validate<FloatType>(topology);
      programs_.push_back({code_.size(), values_.size(),
                           static_cast<std::uint32_t>(tree.splits.size()),
                           tree.output, tree.output_count});
      for (const auto& s : tree.splits) {
        Instruction op{s.feature, s.left, s.right, s.comparison, s.missing, {}};
        if (s.comparison == Comparison::In) {
          op.set = sets_.size();
          const auto start = categories_.size();
          sets_.push_back({start, s.categories.size()});
          categories_.insert(categories_.end(), s.categories.begin(),
                             s.categories.end());
          std::sort(categories_.begin() + start, categories_.end());
        } else {
          op.threshold = s.threshold;
        }
        code_.push_back(op);
      }
      for (double value : tree.leaves) {
        values_.push_back(fuse_weights ? value * tree.weight : value);
      }
    }
  }

  /// Owned buffer capacity, excluding the object and prediction scratch.
  [[nodiscard]] std::size_t size_bytes() const noexcept {
    return programs_.capacity() * sizeof(Program) +
           code_.capacity() * sizeof(Instruction) +
           sets_.capacity() * sizeof(Set) +
           categories_.capacity() * sizeof(std::uint32_t) +
           values_.capacity() * sizeof(double);
  }

  /// Write consecutive stored leaf vectors for the selected tree prefix.
  void contributions(std::span<const FloatType> row,
                     std::size_t limit,
                     std::span<double> out) const {
    auto next = out.begin();
    for (const auto& tree : std::span(programs_).first(limit)) {
      const auto values = select(tree, row);
      next = std::copy(values.begin(), values.end(), next);
    }
  }

  /// Overwrite validated [N,D] sums for the prefix covered by weights.
  void evaluate(std::span<const FloatType> input,
                std::size_t rows,
                std::size_t columns,
                std::span<double> out,
                std::size_t dimensions,
                std::span<const double> weights,
                bool accurate) const {
    std::fill(out.begin(), out.end(), 0.);
    std::vector<double> correction(accurate ? dimensions : 0);
    for (std::size_t i = 0; i < rows; ++i) {
      const auto row = input.subspan(i * columns, columns);
      auto result = out.subspan(i * dimensions, dimensions);
      std::fill(correction.begin(), correction.end(), 0.);
      for (std::size_t t = 0; t < weights.size(); ++t) {
        const auto& tree = programs_[t];
        const auto values = select(tree, row);
        for (std::size_t j = 0; j < values.size(); ++j) {
          auto& sum = result[tree.output + j];
          const double x = values[j] * weights[t];
          if (accurate) {
            AddCompensated(sum, correction[tree.output + j], x);
          } else {
            sum += x;
          }
        }
      }
      for (std::size_t j = 0; j < correction.size(); ++j) {
        result[j] += correction[j];
      }
    }
  }

  /// The reconstructed views borrow stored values and expire on return.
  template <class F>
  void with_views(std::span<const double> weights, F fn) const {
    std::vector<Split<FloatType>> splits;
    splits.reserve(code_.size());
    for (const auto& s : code_) {
      Split<FloatType> split{s.feature, s.left, s.right};
      split.comparison = s.comparison;
      split.missing = s.missing;
      if (s.comparison == Comparison::In) {
        split.categories = categories(s.set);
      } else {
        split.threshold = s.threshold;
      }
      splits.push_back(split);
    }
    std::vector<Tree<FloatType>> views;
    views.reserve(programs_.size());
    for (const auto& tree : programs_) {
      const auto count = (std::size_t{tree.splits} + 1) * tree.count;
      views.push_back({std::span(splits).subspan(tree.root, tree.splits),
                       std::span(values_).subspan(tree.values, count),
                       tree.output, tree.count, weights[views.size()]});
    }
    fn(std::span<const Tree<FloatType>>(views));
  }
};

}  // namespace pixie::decision_tree::detail
