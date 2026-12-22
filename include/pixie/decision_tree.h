#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <version>

#if defined(__cpp_lib_mdspan) && __cpp_lib_mdspan >= 202207L
#include <concepts>
#include <mdspan>
#include <vector>
#endif

namespace pixie::decision_tree {

/// Numerical split on a zero-based feature. Left means <=, or < when strict.
/// NaN inputs use nan_right instead. Children are split indices or ~leaf_id.
/// Split 0 is the root. An empty table represents a single leaf. For n splits,
/// every split and every leaf in [0,n] must occur exactly once in the tree.
template <class FloatType>
struct NumericSplit {
  std::uint32_t feature;
  FloatType threshold;
  std::int32_t left;
  std::int32_t right;
  bool strict = false;
  bool nan_right = false;
  // Mixed predicates historically route nonmembers right. Only the compiled
  // forest encoders distinguish a missing category from an unknown one.
  bool category_nan_left = false;
};

/// Immutable numerical tree. Implementations own their representation, not
/// leaf payloads. An optional construction output maps local IDs to input IDs.
template <class Derived, class FloatType>
class DecisionTreeBase {
 public:
  using value_type = FloatType;

  /// evaluate_impl(row) returns a local ID in [0,leaf_count()). It borrows
  /// row only for this call and throws invalid_argument for a short dense row.
  [[nodiscard]] std::uint32_t evaluate(std::span<const FloatType> row) const {
    return static_cast<const Derived&>(*this).evaluate_impl(row);
  }

  /// leaf_count_impl() returns the number of leaves, including a constant root.
  [[nodiscard]] std::size_t leaf_count() const noexcept {
    return static_cast<const Derived&>(*this).leaf_count_impl();
  }

  /// size_bytes_impl() reports owned buffer capacity, excluding the object,
  /// allocator overhead, temporary construction storage and caller payloads.
  [[nodiscard]] std::size_t size_bytes() const noexcept {
    return static_cast<const Derived&>(*this).size_bytes_impl();
  }

 protected:
  DecisionTreeBase() = default;
  ~DecisionTreeBase() = default;
};

/// Predicate for taking the left child: strict less, inclusive less or set
/// membership.
enum class Comparison : std::uint8_t { Less, LessEqual, In };

/// Child selected for a missing feature value.
enum class MissingDirection : std::uint8_t { Left, Right };

/// Encode a zero-based split index. Throws invalid_argument above INT32_MAX.
[[nodiscard]] constexpr std::int32_t node(std::size_t index) {
  if (index > INT32_MAX) {
    throw std::invalid_argument("Split index exceeds INT32_MAX");
  }
  return static_cast<std::int32_t>(index);
}

/// Encode a zero-based leaf index as its complement. Throws invalid_argument
/// above INT32_MAX. Both helpers check representation, not tree membership.
[[nodiscard]] constexpr std::int32_t leaf(std::size_t index) {
  return ~node(index);
}

/// Split on a zero-based feature. True goes left, false goes right and NaN
/// follows missing. Children are encoded with node() or leaf(). Only In uses
/// the borrowed categories; numeric comparisons use threshold.
template <class FloatType>
struct Split {
  std::uint32_t feature;
  std::int32_t left;
  std::int32_t right;
  FloatType threshold = 0;
  Comparison comparison = Comparison::LessEqual;
  MissingDirection missing = MissingDirection::Left;
  std::span<const std::uint32_t> categories = {};
};

/// Borrowed tree description. Keep all spans, including category sets, valid
/// through construction. For n splits, the tree rooted at node(0) must visit
/// each split in [0,n) and each leaf in [0,n+1) exactly once. With no splits,
/// leaf(0) is the root. Leaves are row-major [n+1,output_count]. Each leaf
/// contributes its values times weight to [output,output+output_count), a
/// nonempty subrange of the forest outputs, and zero elsewhere.
template <class FloatType>
struct Tree {
  std::span<const Split<FloatType>> splits;
  std::span<const double> leaves;
  std::uint32_t output = 0;
  std::uint32_t output_count = 1;
  double weight = 1;
};

/// Forest dimensions and score transformation. Zero feature_count infers the
/// required width. output_count must be positive. Bias, borrowed through
/// construction, is empty for zero bias or has one entry per output.
struct ForestOptions {
  std::size_t feature_count = 0;
  std::size_t output_count = 1;
  std::span<const double> bias = {};
  double scale = 1;
};

/// Select fast summation or higher accuracy when combining tree scores.
enum class Accumulation : std::uint8_t { Fast, Accurate };

/// Per-call options for aggregate prediction.
struct PredictionOptions {
  Accumulation accumulation = Accumulation::Fast;
};

#if defined(__cpp_lib_mdspan) && __cpp_lib_mdspan >= 202207L
namespace detail {
template <class Layout>
concept ForestLayout = std::same_as<Layout, std::layout_right> ||
                       std::same_as<Layout, std::layout_left> ||
                       std::same_as<Layout, std::layout_stride>;
}  // namespace detail
#endif

/// Immutable forest with M trees and D outputs. Predictions borrow disjoint
/// input and output buffers for one call. All flat arrays are row-major.
/// The facade throws invalid_argument for inconsistent shapes or size overflow
/// before dispatch. Implementations must support zero rows and overwrite all
/// result elements without retaining either buffer.
template <class Derived, class FloatType>
class DecisionForestBase {
 public:
  using value_type = FloatType;

  /// tree_count_impl() returns M, including constant trees.
  [[nodiscard]] std::size_t tree_count() const noexcept {
    return static_cast<const Derived&>(*this).tree_count_impl();
  }

  /// feature_count_impl() returns the minimum row width, possibly zero.
  [[nodiscard]] std::size_t feature_count() const noexcept {
    return static_cast<const Derived&>(*this).feature_count_impl();
  }

  /// output_count_impl() returns D, the positive number of scores per row.
  [[nodiscard]] std::size_t output_count() const noexcept {
    return static_cast<const Derived&>(*this).output_count_impl();
  }

  /// leaf_count_impl() counts leaves across all trees, not payload elements.
  [[nodiscard]] std::size_t leaf_count() const noexcept {
    return static_cast<const Derived&>(*this).leaf_count_impl();
  }

  /// size_bytes_impl() reports owned buffer capacity, excluding the object,
  /// allocator overhead and temporary storage.
  [[nodiscard]] std::size_t size_bytes() const noexcept {
    return static_cast<const Derived&>(*this).size_bytes_impl();
  }

  /// Predict one row via the batch overload. Throws invalid_argument if D is
  /// not one or the row has fewer than feature_count() elements.
  [[nodiscard]] double predict(std::span<const FloatType> row,
                               PredictionOptions options = {}) const {
    double result;
    predict(row, 1, row.size(), {&result, 1}, options);
    return result;
  }

  /// predict_impl(input, rows, columns, output, options) receives exactly
  /// [rows,columns] inputs with columns >= feature_count() and writes exactly
  /// [rows,D] scores: bias plus scale times the sum of weighted tree values.
  void predict(std::span<const FloatType> input,
               std::size_t rows,
               std::size_t columns,
               std::span<double> output,
               PredictionOptions options = {}) const {
    if (input.size() != input_size(rows, columns) ||
        output.size() != product(rows, output_count())) {
      throw std::invalid_argument("Invalid prediction buffer size");
    }
    static_cast<const Derived&>(*this).predict_impl(input, rows, columns,
                                                    output, options);
  }

  /// predict_per_tree_impl(input, rows, columns, output) takes the same input
  /// as predict and writes exactly [rows,M,D] weighted contributions in source
  /// tree order, without forest bias or scale.
  void predict_per_tree(std::span<const FloatType> input,
                        std::size_t rows,
                        std::size_t columns,
                        std::span<double> output) const {
    if (input.size() != input_size(rows, columns) ||
        output.size() != product(product(rows, tree_count()), output_count())) {
      throw std::invalid_argument("Invalid per-tree buffer size");
    }
    static_cast<const Derived&>(*this).predict_per_tree_impl(input, rows,
                                                             columns, output);
  }

#if defined(__cpp_lib_mdspan) && __cpp_lib_mdspan >= 202207L
  /// As for flat predict, with input [N,columns] and output [N,D] or [N]
  /// for D=1. Both mdspan overloads accept default accessors and layout_right,
  /// layout_left or positive layout_stride. Only views that are not contiguous
  /// in row-major order need temporary storage. Padding is not written.
  template <class InputElement,
            class X,
            detail::ForestLayout L,
            class Y,
            detail::ForestLayout R>
    requires((std::same_as<InputElement, FloatType> ||
              std::same_as<InputElement, const FloatType>) &&
             X::rank() == 2 && (Y::rank() == 1 || Y::rank() == 2))
  void predict(std::mdspan<InputElement, X, L> input,
               std::mdspan<double, Y, R> output,
               PredictionOptions options = {}) const {
    predict_views<false>(input, output, options);
  }

  /// As for flat predict_per_tree, with input [N,columns] and output [N,M,D]
  /// or [N,M] for D=1. Same layout and scratch rules as mdspan predict.
  template <class InputElement,
            class X,
            detail::ForestLayout L,
            class Y,
            detail::ForestLayout R>
    requires((std::same_as<InputElement, FloatType> ||
              std::same_as<InputElement, const FloatType>) &&
             X::rank() == 2 && (Y::rank() == 2 || Y::rank() == 3))
  void predict_per_tree(std::mdspan<InputElement, X, L> input,
                        std::mdspan<double, Y, R> output) const {
    predict_views<true>(input, output, {});
  }
#endif

 protected:
  DecisionForestBase() = default;
  ~DecisionForestBase() = default;

 private:
  static std::size_t product(std::size_t a, std::size_t b) {
    if (b && a > SIZE_MAX / b) {
      throw std::invalid_argument("Prediction size overflow");
    }
    return a * b;
  }

  std::size_t input_size(std::size_t rows, std::size_t columns) const {
    if (columns < feature_count()) {
      throw std::invalid_argument("Too few feature columns");
    }
    return product(rows, columns);
  }

#if defined(__cpp_lib_mdspan) && __cpp_lib_mdspan >= 202207L
  // The caller has checked the extent product. Singleton strides are
  // immaterial.
  template <class View>
  static bool row_major(View view) {
    std::size_t stride = 1;
    for (std::size_t i = View::rank(); i-- > 0;) {
      if (view.extent(i) > 1 &&
          static_cast<std::size_t>(view.stride(i)) != stride) {
        return false;
      }
      stride *= view.extent(i);
    }
    return true;
  }

  template <bool PerTree, class Input, class Output>
  void predict_views(Input input,
                     Output output,
                     PredictionOptions options) const {
    const std::size_t rows = input.extent(0);
    const std::size_t columns = input.extent(1);
    const auto inputs = input_size(rows, columns);
    const auto dimensions = output_count();
    constexpr std::size_t axis = PerTree ? 2 : 1;
    const std::size_t width = Output::rank() > axis ? output.extent(axis) : 1;
    if (static_cast<std::size_t>(output.extent(0)) != rows ||
        width != dimensions) {
      throw std::invalid_argument("Invalid prediction shape");
    }
    std::size_t outputs = rows;
    if constexpr (PerTree) {
      if (static_cast<std::size_t>(output.extent(1)) != tree_count()) {
        throw std::invalid_argument("Invalid tree count in output");
      }
      outputs = product(rows, tree_count());
    }
    outputs = product(outputs, dimensions);

    std::vector<FloatType> packed;
    const FloatType* data = input.data_handle();
    if (inputs && !row_major(input)) {
      packed.reserve(inputs);
      for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < columns; ++j) {
          packed.push_back(input[i, j]);
        }
      }
      data = packed.data();
    }

    std::vector<double> scratch;
    if (outputs && !row_major(output)) {
      scratch.resize(outputs);
    }
    std::span<double> result(
        scratch.empty() ? output.data_handle() : scratch.data(), outputs);
    if constexpr (PerTree) {
      predict_per_tree({data, inputs}, rows, columns, result);
    } else {
      predict({data, inputs}, rows, columns, result, options);
    }

    if (!scratch.empty()) {
      auto next = scratch.begin();
      for (std::size_t i = 0; i < rows; ++i) {
        if constexpr (Output::rank() == 1) {
          output[i] = *next++;
        } else {
          for (std::size_t j = 0;
               j < static_cast<std::size_t>(output.extent(1)); ++j) {
            if constexpr (Output::rank() == 2) {
              output[i, j] = *next++;
            } else {
              for (std::size_t k = 0; k < dimensions; ++k) {
                output[i, j, k] = *next++;
              }
            }
          }
        }
      }
    }
  }
#endif
};

}  // namespace pixie::decision_tree
