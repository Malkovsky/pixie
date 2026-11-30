#pragma once

#include <pixie/tree/detail/bp_micro.h>
#include <pixie/tree/detail/dfuds_micro.h>
#include <pixie/tree/traversal_context.h>

namespace pixie::adapters {

/// Independent inspection result. IDs and edges use source ordinals.
class OrdinalPart {
 public:
  struct Row {
    size_t node, parent, first, count;
    bool complete;
  };
  template <class Part, class Ordinal>
  static OrdinalPart copy(const Part& part, Ordinal ordinal) {
    OrdinalPart result;
    result.rows_.reserve(part.size());
    result.children_.reserve(part.size() - part.root_count());
    for (size_t local : part.nodes()) {
      result.rows_.push_back({ordinal(local), ordinal(part.parent(local)),
                              result.children_.size(), part.degree(local),
                              part.children_complete(local)});
      part.for_each_child(
          local, [&](size_t c) { result.children_.push_back(ordinal(c)); });
    }
    return result;
  }

  // The decoder announces each node's children immediately after entering
  // the parent. Preorder IDs cover one contiguous interval on a hit.
  template <class Decoder>
  static std::optional<OrdinalPart> micro(std::span<const uint64_t> words,
                                          size_t size,
                                          tree::TreeNode root) {
    Decoder decoder;
    if (!decoder.load(words, Decoder::bit_size(size), root)) {
      return {};
    }
    OrdinalPart result;
    result.rows_.resize(decoder.size());
    result.children_.reserve(decoder.size() - 1);
    result.rows_.front().parent = root.number;
    size_t parent = root.number;
    auto visit = [&](tree::TreeNode node, bool entering) {
      if (!entering) {
        return;
      }
      parent = node.number;
      auto& row = result.rows_[parent - root.number];
      row.node = parent;
      row.first = result.children_.size();
      row.complete = true;
    };
    auto child = [&](tree::TreeNode node) {
      result.rows_[node.number - root.number].parent = parent;
      ++result.rows_[parent - root.number].count;
      result.children_.push_back(node.number);
    };
    decoder.walk(visit, child);
    return result;
  }
  const std::vector<Row>& rows() const noexcept { return rows_; }
  const Row* find(size_t n) const noexcept {
    if (rows_.empty() || n < rows_.front().node || n > rows_.back().node) {
      return nullptr;
    }
    auto offset = n - rows_.front().node;
    if (offset < rows_.size() && rows_[offset].node == n) {
      return &rows_[offset];
    }
    auto it = std::lower_bound(
        rows_.begin(), rows_.end(), n,
        [](const Row& row, size_t id) { return row.node < id; });
    return it != rows_.end() && it->node == n ? &*it : nullptr;
  }
  std::span<const size_t> children(const Row& row) const {
    return std::span<const size_t>(children_).subspan(row.first, row.count);
  }
  size_t bytes() const noexcept {
    return rows_.capacity() * sizeof(Row) +
           children_.capacity() * sizeof(size_t);
  }

 private:
  friend class RuntimeRootIndex;
  std::vector<Row> rows_;
  std::vector<size_t> children_;
};

/// Inspection owns its snapshot. Forest units keep their compact native
/// topology; ordinal labels are translated at the inspection boundary.
class RuntimeInspection {
  struct ForestSnapshot {
    size_t base;
    tree::ForestUnitPart unit;
    size_t local(size_t n) const { return unit.find_by_number(n - base); }
  };
  RuntimeTree tree_;
  std::variant<OrdinalPart, ForestSnapshot> data_;
  const OrdinalPart::Row& row(size_t n) const {
    auto* row = std::get<OrdinalPart>(data_).find(n);
    if (!row) {
      throw std::out_of_range("node outside inspected part");
    }
    return *row;
  }

 public:
  RuntimeInspection(const RuntimeTree& tree, OrdinalPart part)
      : tree_(tree), data_(std::move(part)) {}
  RuntimeInspection(const RuntimeTree& tree,
                    size_t base,
                    tree::ForestUnitPart unit)
      : tree_(tree), data_(ForestSnapshot{base, std::move(unit)}) {}
  const RuntimeTree& source_tree() const { return tree_; }
  size_t root_count() const noexcept {
    if (auto f = std::get_if<ForestSnapshot>(&data_)) {
      return f->unit.root_count();
    }
    return size() != 0;
  }
  std::optional<size_t> root() const {
    return size() ? std::optional(node_at(0)) : std::nullopt;
  }
  size_t degree(size_t n) const { return native_degree(tree_.native(n)); }
  size_t child(size_t n, size_t i) const {
    return tree_.external(native_child(tree_.native(n), i));
  }
  auto children(size_t n) const {
    return tree_.external(native_children(tree_.native(n)));
  }
  auto parent(size_t n) const {
    return tree_.external(native_parent(tree_.native(n)));
  }
  auto path(size_t a, size_t b) const {
    return tree_.external(native_path(tree_.native(a), tree_.native(b)));
  }

 private:
  size_t native_degree(size_t n) const {
    if (auto f = std::get_if<ForestSnapshot>(&data_)) {
      return f->unit.degree(f->local(n));
    }
    return row(n).count;
  }
  size_t native_child(size_t n, size_t i) const {
    if (i >= native_degree(n)) {
      throw std::out_of_range("child index outside part");
    }
    if (auto f = std::get_if<ForestSnapshot>(&data_)) {
      return f->base + f->unit.child(f->local(n), i);
    }
    return std::get<OrdinalPart>(data_).children(row(n))[i];
  }
  std::vector<size_t> native_path(size_t a, size_t b) const {
    if (auto f = std::get_if<ForestSnapshot>(&data_)) {
      auto ids = f->unit.tree_path(f->local(a), f->local(b));
      for (auto& id : ids) {
        id += f->base;
      }
      return ids;
    }
    row(a);
    row(b);
    std::vector<size_t> out, scratch;
    tree::detail::collect_tree_path<true>(
        a, b, out, scratch, [](size_t n) { return n; },
        [&](size_t n) { return row(n).parent; });
    return out;
  }

 public:
  size_t size() const noexcept {
    if (auto f = std::get_if<ForestSnapshot>(&data_)) {
      return f->unit.size();
    }
    return std::get<OrdinalPart>(data_).rows().size();
  }
  size_t node_at(size_t i) const {
    if (auto f = std::get_if<ForestSnapshot>(&data_)) {
      return tree_.external(f->base + f->unit.find_by_number(i));
    }
    return tree_.external(std::get<OrdinalPart>(data_).rows().at(i).node);
  }
  bool children_complete(size_t id) const {
    auto n = tree_.native(id);
    if (auto f = std::get_if<ForestSnapshot>(&data_)) {
      return f->unit.children_complete(f->local(n));
    }
    return row(n).complete;
  }

 private:
  std::vector<size_t> native_children(size_t n) const {
    if (auto f = std::get_if<ForestSnapshot>(&data_)) {
      std::vector<size_t> ids;
      f->unit.for_each_child(f->local(n),
                             [&](size_t c) { ids.push_back(f->base + c); });
      return ids;
    }
    auto ids = std::get<OrdinalPart>(data_).children(row(n));
    return {ids.begin(), ids.end()};
  }
  std::optional<size_t> native_parent(size_t n) const {
    size_t parent;
    if (auto f = std::get_if<ForestSnapshot>(&data_)) {
      parent = f->base + f->unit.parent(f->local(n));
    } else {
      parent = row(n).parent;
    }
    return n == parent ? std::nullopt : std::optional(parent);
  }
};
/// Immutable root-connected prefix with lookup by native ordinal. A caller
/// can attach it to multiple independent contexts over the same model.
class RuntimeRootIndex {
  friend class RuntimeTraversalContext;
  RuntimeTree tree_;
  OrdinalPart prefix_;

 public:
  RuntimeRootIndex(const RuntimeTree& source, size_t budget)
      : tree_(source.with_permutation({})) {
    const auto& tree = tree_;
    const size_t capacity = std::min(
        tree.size(), budget / (sizeof(OrdinalPart::Row) + sizeof(size_t)));
    if (!capacity) {
      return;
    }
    auto& rows = prefix_.rows_;
    auto& children = prefix_.children_;
    rows.reserve(capacity);
    children.reserve(capacity - 1);
    if (prefix_.bytes() > budget) {
      prefix_ = {};
      return;
    }
    size_t root = *tree.root();
    rows.push_back({root, root, 0, 0, false});
    for (size_t i = 0; i < rows.size(); ++i) {
      auto& row = rows[i];
      const size_t degree = tree.degree(row.node);
      if (degree > capacity - rows.size()) {
        continue;
      }
      row.first = children.size();
      row.count = degree;
      row.complete = true;
      const auto siblings = tree.children(row.node);
      for (auto c : siblings) {
        children.push_back(c);
        rows.push_back({c, row.node, 0, 0, false});
      }
    }
    std::sort(rows.begin(), rows.end(),
              [](auto& a, auto& b) { return a.node < b.node; });
  }
  size_t allocated_bytes() const { return prefix_.bytes(); }
};

/// Caller-owned navigation state. scan() produces a detached snapshot;
/// fetch() only replaces retained topology after a successful probe.
class RuntimeTraversalContext : private RuntimeNumbering {
  using FC = tree::ForestCoverTree;
  using Reader = tree::TreeTraversalContext<FC>;
  RuntimeTree tree_;
  const FC* forest_ = nullptr;
  std::optional<Reader> reader_;
  std::shared_ptr<const RuntimeRootIndex> index_;
  OrdinalPart part_;
  size_t budget_;
  bool auto_probe_;
  size_t previous_ = SIZE_MAX;
  unsigned repeats_ = 0;
  size_t descended_to_ = SIZE_MAX;
  unsigned descent_cooldown_ = 0;
  size_t candidate_degree_ = SIZE_MAX;

  const OrdinalPart* lookup(size_t n,
                            const OrdinalPart::Row*& row) const noexcept {
    if ((row = part_.find(n))) {
      return &part_;
    }
    if (index_ && (row = index_->prefix_.find(n))) {
      return &index_->prefix_;
    }
    return nullptr;
  }
  // Random one-off queries rarely recover the cost of materializing a part.
  // Probe a repeatedly navigated anchor once, including on a probe miss.
  void consider(size_t n) {
    if (!auto_probe_) {
      return;
    }
    if (previous_ != n) {
      previous_ = n;
      repeats_ = 1;
      candidate_degree_ = SIZE_MAX;
    } else if (repeats_ < 8 && ++repeats_ == 8) {
      native_fetch(n);
    }
  }

 public:
  RuntimeTraversalContext(const RuntimeTree& tree,
                          NavigationUse use,
                          std::optional<size_t> bytes,
                          std::shared_ptr<const RuntimeRootIndex> index)
      : tree_(tree.with_permutation({})),
        index_(std::move(index)),
        budget_(bytes.value_or(tree.encoding() == "fc"
                                   ? Reader::default_cache_bytes
                                   : tree::kDefaultTraversalBytes)),
        auto_probe_(budget_ >= sizeof(OrdinalPart::Row) &&
                    use == NavigationUse::kQueries &&
                    (tree.encoding() == "bp" || tree.encoding() == "dfuds")) {
    permutation_ = tree.permutation_;
    if (index_ && !tree_.shares_model(index_->tree_)) {
      throw std::invalid_argument("root index belongs to another tree");
    }
    if (auto p = std::get_if<RuntimeTree::Ptr<FC>>(&tree_.data_)) {
      forest_ = &(*p)->tree;
      if (tree_.size()) {
        const size_t slots =
            std::min(forest_->unit_count(), budget_ / Reader::slot_bytes());
        reader_.emplace(*forest_, slots * Reader::slot_bytes());
      }
    }
  }
  size_t size() const noexcept { return tree_.size(); }
  auto root() const { return external(tree_.root()); }
  size_t allocated_bytes() const {
    return reader_ ? reader_->allocated_bytes() : part_.bytes();
  }

 private:
  std::optional<OrdinalPart> probe(size_t n) const {
    return tree_.visit([&](auto& m) -> std::optional<OrdinalPart> {
      auto& t = m.tree;
      auto h = t.find_by_number(n);
      if constexpr (std::is_same_v<std::decay_t<decltype(t)>, FC>) {
        return {};  // Forest units are handled by the native reader.
      } else if constexpr (tree::detail::tree_traversal::Encoding<
                               std::decay_t<decltype(t)>>::value == 0) {
        return OrdinalPart::micro<tree::detail::bp_micro::BpMicroSubtree<256>>(
            t.encoding_words(), t.size(), h);
      } else if constexpr (tree::detail::tree_traversal::Encoding<
                               std::decay_t<decltype(t)>>::value == 1) {
        return OrdinalPart::micro<
            tree::detail::dfuds_micro::DfudsMicroSubtree<256>>(
            t.encoding_words(), t.size(), h);
      } else {
        tree::TreeTraversalContext<std::decay_t<decltype(t)>> probe(t);
        auto part = probe.fetch(h, 256);
        return OrdinalPart::copy(
            part, [&](size_t i) { return part.source_node(i).number; });
      }
    });
  }

 public:
  std::optional<RuntimeInspection> scan(size_t id) const {
    auto n = native(id);
    if (forest_) {
      auto h = forest_->find_by_number(n);
      return RuntimeInspection(tree_.with_permutation(permutation_),
                               n - h.local, forest_->inspect_unit(h.unit));
    }
    auto part = probe(n);
    if (!part) {
      return {};
    }
    return RuntimeInspection(tree_.with_permutation(permutation_),
                             std::move(*part));
  }
  bool fetch(size_t n) { return native_fetch(native(n)); }
  size_t degree(size_t n) { return native_degree(native(n)); }
  size_t child(size_t n, size_t i) {
    return external(native_child(native(n), i));
  }
  std::vector<size_t> children(size_t n) {
    return external(native_children(native(n)));
  }
  std::optional<size_t> parent(size_t n) {
    if (!permutation_) {
      return native_parent(n);
    }
    return external(native_parent(permutation_->inverse(n)));
  }
  std::vector<size_t> path(size_t a, size_t b) {
    return external(native_path(native(a), native(b)));
  }

 private:
  bool native_fetch(size_t n) {
    if (n >= size()) {
      throw std::out_of_range("Invalid node");
    }
    if (reader_) {
      if (!reader_->allocated_bytes()) {
        return false;
      }
      reader_->navigate_by_number(n);
      return true;
    }
    if (part_.find(n)) {
      return true;
    }
    if (!budget_) {
      return false;
    }
    auto candidate = probe(n);
    if (!candidate || candidate->rows().empty() ||
        candidate->bytes() > budget_) {
      return false;
    }
    part_ = std::move(*candidate);
    return true;
  }

  size_t native_degree(size_t n) {
    const OrdinalPart::Row* row;
    if (lookup(n, row) && row->complete) {
      return row->count;
    }
    if (reader_) {
      return reader_->navigate_by_number(n).degree();
    }
    if (!auto_probe_) {
      return tree_.native_degree(n);
    }
    consider(n);
    if (candidate_degree_ == SIZE_MAX) {
      candidate_degree_ = tree_.native_degree(n);
    }
    return candidate_degree_;
  }
  std::vector<size_t> native_children(size_t n) {
    const OrdinalPart::Row* row;
    if (auto p = lookup(n, row); p && row->complete) {
      auto ids = p->children(*row);
      return {ids.begin(), ids.end()};
    }
    if (reader_) {
      std::vector<size_t> result;
      reader_->navigate_by_number(n).for_each_child(
          [&](auto c) { result.push_back(forest_->number(c)); });
      return result;
    }
    consider(n);
    return tree_.children(n);
  }
  size_t native_child(size_t n, size_t i) {
    const OrdinalPart::Row* row;
    if (auto p = lookup(n, row); p && row->complete) {
      if (i >= row->count) {
        throw std::out_of_range("child index outside node");
      }
      return descended_to_ = p->children(*row)[i];
    }
    if (reader_) {
      return forest_->number(reader_->navigate_by_number(n).child(i));
    }
    // Two successive child steps establish a descent. On large subtrees,
    // sample later anchors instead of probing every step of a deep chain.
    if (auto_probe_ && descended_to_ == n) {
      if (descent_cooldown_) {
        --descent_cooldown_;
      } else if (!native_fetch(n)) {
        descent_cooldown_ = 7;
      }
    }
    consider(n);
    if (previous_ == n && candidate_degree_ != SIZE_MAX) {
      if (i >= candidate_degree_) {
        throw std::out_of_range("child index outside node");
      }
      return descended_to_ = tree_.visit([&](auto& m) {
        const auto h = m.tree.find_by_number(n);
        return m.tree.number(m.tree.child(h, i));
      });
    }
    return descended_to_ = tree_.child(n, i);
  }
  std::optional<size_t> native_parent(size_t n) {
    const OrdinalPart::Row* row;
    if (lookup(n, row) && row->parent != n) {
      return row->parent;
    }
    if (reader_) {
      const auto view = reader_->navigate_by_number(n);
      if (view.is_root()) {
        return {};
      }
      return forest_->number(view.parent());
    }
    return tree_.native_parent(n);
  }
  std::vector<size_t> native_path(size_t a, size_t b) {
    // Native path walkers retain handles across ancestor steps. Use ordinal
    // lookups only when the entire path is represented in one snapshot.
    const OrdinalPart* connected = nullptr;
    if (index_ && index_->prefix_.find(a) && index_->prefix_.find(b)) {
      connected = &index_->prefix_;
    } else if (auto_probe_ && part_.find(a) && part_.find(b)) {
      connected = &part_;
    }
    if (connected) {
      std::vector<size_t> out, scratch;
      tree::detail::collect_tree_path(
          a, b, out, scratch, [](size_t n) { return n; },
          [&](size_t n) { return connected->find(n)->parent; });
      return out;
    }
    if (reader_) {
      std::vector<FC::Node> path, scratch;
      reader_->tree_path(forest_->find_by_number(a), forest_->find_by_number(b),
                         path, scratch);
      std::vector<size_t> ids;
      ids.reserve(path.size());
      for (auto h : path) {
        ids.push_back(forest_->number(h));
      }
      return ids;
    }
    return tree_.path(a, b);
  }
};

inline RuntimeTraversalContext RuntimeTree::traversal_context(
    NavigationUse use,
    std::optional<size_t> bytes,
    std::shared_ptr<const RuntimeRootIndex> index) const {
  return {*this, use, bytes, std::move(index)};
}
inline std::shared_ptr<const RuntimeRootIndex>
RuntimeTree::root_navigation_index(size_t bytes) const {
  return std::make_shared<const RuntimeRootIndex>(*this, bytes);
}
}  // namespace pixie::adapters
