#pragma once

#include <algorithm>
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

/// Model data borrowed only during construction, including all nested spans.
/// Zero feature_count infers the required width. output_count must be positive.
/// Bias is empty for zero bias or has one entry per output.
template <class FloatType>
struct ForestDescriptor {
  std::span<const Tree<FloatType>> trees = {};
  std::size_t feature_count = 0;
  std::size_t output_count = 1;
  std::span<const double> bias = {};
  double scale = 1;
  /// Fold weights into stored leaves. Otherwise retain the original leaves
  /// and apply each weight only during aggregate prediction.
  bool fuse_weights = true;
};

/// Construction and deserialization policy. Never serialized.
enum class Optimization : std::uint8_t {
  /// Allow an additional index for short batches on eligible models. Each
  /// output channel has its own 16 MiB limit on mask or traversal entries.
  /// This is not a bound on total model storage. Use Throughput to skip them.
  Balanced,
  /// Skip the additional index to save memory. Single-row prediction still
  /// works.
  Throughput,
  /// Explicitly use scalar traversal, including for vector-valued leaves and
  /// models exceeding packed program limits. Never selected automatically.
  Scalar
};

/// Select fast summation or higher accuracy when combining tree scores.
enum class Accumulation : std::uint8_t { Fast, Accurate };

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
/// before dispatch. Metadata spans borrow the forest until destruction, move
/// or assignment. Implementations overwrite all results without retaining
/// either buffer. The facade handles empty batches and empty prefixes.
template <class Derived, class FloatType>
class DecisionForestBase {
 public:
  using value_type = FloatType;

  /// tree_output_offsets_impl() returns M+1 prefix sums of tree widths,
  /// starting at zero. Tree i occupies columns [offsets[i],offsets[i+1]).
  [[nodiscard]] std::span<const std::size_t> tree_output_offsets()
      const noexcept {
    return static_cast<const Derived&>(*this).tree_output_offsets_impl();
  }

  /// tree_outputs_impl() returns the first zero-based aggregate channel for
  /// each of the M trees in source order. Subsequent channels are consecutive.
  [[nodiscard]] std::span<const std::size_t> tree_outputs() const noexcept {
    return static_cast<const Derived&>(*this).tree_outputs_impl();
  }

  /// weights_impl() returns M source-order multipliers, all ones if fused.
  [[nodiscard]] std::span<const double> weights() const noexcept {
    return static_cast<const Derived&>(*this).weights_impl();
  }

  /// bias_impl() returns D additive offsets, including implicit zeros.
  [[nodiscard]] std::span<const double> bias() const noexcept {
    return static_cast<const Derived&>(*this).bias_impl();
  }

  /// scale_impl() returns the common multiplier applied before adding bias.
  [[nodiscard]] double scale() const noexcept {
    return static_cast<const Derived&>(*this).scale_impl();
  }

  /// fuse_weights_impl() reports whether stored leaves include tree weights.
  [[nodiscard]] bool fuse_weights() const noexcept {
    return static_cast<const Derived&>(*this).fuse_weights_impl();
  }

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
                               Accumulation accumulation = Accumulation::Fast,
                               std::size_t tree_limit = SIZE_MAX) const {
    double result;
    predict(row, 1, row.size(), {&result, 1}, accumulation, tree_limit);
    return result;
  }

  /// predict_impl(input, rows, columns, output, accumulation, k) receives
  /// exactly [rows,columns] inputs with columns >= feature_count() and writes
  /// exactly [rows,D] scores: bias plus scale times the sum of weighted tree
  /// values. Use source trees [0,k) without renormalization. SIZE_MAX means M,
  /// zero returns bias. Other limits above M throw invalid_argument.
  void predict(std::span<const FloatType> input,
               std::size_t rows,
               std::size_t columns,
               std::span<double> output,
               Accumulation accumulation = Accumulation::Fast,
               std::size_t tree_limit = SIZE_MAX) const {
    const auto k = prefix(tree_limit);
    if (input.size() != input_size(rows, columns) ||
        output.size() != product(rows, output_count())) {
      throw std::invalid_argument("Invalid prediction buffer size");
    }
    if (!k) {
      const auto offsets = bias();
      while (!output.empty()) {
        std::copy(offsets.begin(), offsets.end(), output.begin());
        output = output.subspan(offsets.size());
      }
    } else if (rows) {
      static_cast<const Derived&>(*this).predict_impl(input, rows, columns,
                                                      output, accumulation, k);
    }
  }

  /// predict_per_tree_impl(input, rows, columns, output, k) takes the same
  /// input and prefix as predict. Writes [rows,tree_output_offsets()[k]]
  /// stored leaf values in source order without bias, scale or separate
  /// weights.
  void predict_per_tree(std::span<const FloatType> input,
                        std::size_t rows,
                        std::size_t columns,
                        std::span<double> output,
                        std::size_t tree_limit = SIZE_MAX) const {
    const auto k = prefix(tree_limit);
    if (input.size() != input_size(rows, columns) ||
        output.size() != product(rows, tree_output_offsets()[k])) {
      throw std::invalid_argument("Invalid per-tree buffer size");
    }
    if (rows && k) {
      static_cast<const Derived&>(*this).predict_per_tree_impl(
          input, rows, columns, output, k);
    }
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
               Accumulation accumulation = Accumulation::Fast,
               std::size_t tree_limit = SIZE_MAX) const {
    predict_views<false>(input, output, accumulation, prefix(tree_limit));
  }

  /// As for flat predict_per_tree, with input [N,columns] and output
  /// [N,tree_output_offsets()[k]]. Same layout rules as mdspan predict.
  template <class InputElement,
            class X,
            detail::ForestLayout L,
            class Y,
            detail::ForestLayout R>
    requires((std::same_as<InputElement, FloatType> ||
              std::same_as<InputElement, const FloatType>) &&
             X::rank() == 2 && Y::rank() == 2)
  void predict_per_tree(std::mdspan<InputElement, X, L> input,
                        std::mdspan<double, Y, R> output,
                        std::size_t tree_limit = SIZE_MAX) const {
    predict_views<true>(input, output, {}, prefix(tree_limit));
  }
#endif

 protected:
  DecisionForestBase() = default;
  ~DecisionForestBase() = default;

 private:
  std::size_t prefix(std::size_t limit) const {
    if (limit == SIZE_MAX) {
      return tree_count();
    }
    if (limit > tree_count()) {
      throw std::invalid_argument("Tree limit exceeds tree count");
    }
    return limit;
  }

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
                     Accumulation accumulation,
                     std::size_t k) const {
    const std::size_t rows = input.extent(0);
    const std::size_t columns = input.extent(1);
    const auto inputs = input_size(rows, columns);
    const auto dimensions = PerTree ? tree_output_offsets()[k] : output_count();
    const std::size_t width = Output::rank() == 2 ? output.extent(1) : 1;
    if (static_cast<std::size_t>(output.extent(0)) != rows ||
        width != dimensions) {
      throw std::invalid_argument("Invalid prediction shape");
    }
    const auto outputs = product(rows, dimensions);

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
      predict_per_tree({data, inputs}, rows, columns, result, k);
    } else {
      predict({data, inputs}, rows, columns, result, accumulation, k);
    }

    if (!scratch.empty()) {
      auto next = scratch.begin();
      for (std::size_t i = 0; i < rows; ++i) {
        if constexpr (Output::rank() == 1) {
          output[i] = *next++;
        } else {
          for (std::size_t j = 0;
               j < static_cast<std::size_t>(output.extent(1)); ++j) {
            output[i, j] = *next++;
          }
        }
      }
    }
  }
#endif
};

}  // namespace pixie::decision_tree
