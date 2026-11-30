#pragma once

#include <pixie/adapters/tree.h>

#include <ostream>
#include <string>
#include <string_view>

namespace pixie::adapters {

enum class TreeDisplayFormat { kText, kDot };

/// Optional zero-column styling sequences for a terminal text diagram.
struct TreeTextStyle {
  std::string_view root, node, omitted, connector, reset;
};

namespace detail {
struct DisplayNode {
  std::optional<size_t> id;
  std::string label;
  bool incomplete = false;
  size_t first = 0, end = 0;
  size_t width = 0, center = 0, offset = 0, children_offset = 0;
};
inline void render_tree_display(std::ostream& out,
                                std::vector<DisplayNode>& nodes,
                                size_t root_count,
                                TreeDisplayFormat format,
                                TreeTextStyle style) {
  if (format == TreeDisplayFormat::kDot) {
    out << "digraph tree {\n  graph [ordering=out];\n  node [shape=circle];\n";
    for (size_t i = 0; i < nodes.size(); ++i) {
      const auto& n = nodes[i];
      if (!n.id) {
        if (i < root_count) {
          out << "  omitted_roots [label=\"...\"];\n";
        }
        continue;
      }
      out << "  n" << n.label << " [label=\"" << n.label << '"';
      if (n.incomplete) {
        out << ", style=dashed, color=\"red\", penwidth=2";
      }
      out << "];\n";
      for (size_t j = n.first; j < n.end; ++j) {
        const auto& child = nodes[j];
        auto name = child.id ? "n" + child.label : "omitted_" + n.label;
        if (!child.id) {
          out << "  " << name << " [label=\"...\"];\n";
        }
        out << "  n" << n.label << " -> " << name << ";\n";
      }
    }
    out << "}\n";
    return;
  }

  // Measure subtrees from the leaves up. A parent sits midway between its
  // outermost children, with enough room on each side for its numeric label.
  for (size_t i = nodes.size(); i-- > 0;) {
    auto& n = nodes[i];
    size_t left = n.label.size() / 2;
    n.center = left;
    n.width = n.label.size();
    if (n.first == n.end) {
      continue;
    }
    size_t span = 0;
    for (size_t j = n.first; j < n.end; ++j) {
      nodes[j].offset = span;
      span += nodes[j].width + 2;
    }
    span -= 2;
    const auto& last = nodes[n.end - 1];
    size_t middle = (nodes[n.first].center + last.offset + last.center) / 2;
    n.children_offset = left > middle ? left - middle : 0;
    n.center = middle + n.children_offset;
    n.width =
        std::max(span + n.children_offset, n.center - left + n.label.size());
  }
  for (size_t i = 1; i < root_count; ++i) {
    nodes[i].offset = nodes[i - 1].offset + nodes[i - 1].width + 2;
  }
  for (size_t first = 0, end = root_count; first < end;) {
    std::string links;
    size_t label_end = 0;
    size_t next = end, column = 0;
    for (size_t i = first; i < end; ++i) {
      const auto& n = nodes[i];
      size_t center = n.offset + n.center;
      const size_t start = center - n.label.size() / 2;
      const auto prefix =
          i == 0 ? style.root : (n.id ? style.node : style.omitted);
      out << std::string(start - label_end, ' ') << prefix << n.label
          << style.reset;
      label_end = start + n.label.size();
      if (n.first == n.end) {
        continue;
      }
      next = n.end;
      for (size_t j = n.first; j < n.end; ++j) {
        nodes[j].offset += n.offset + n.children_offset;
      }
      const size_t left = nodes[n.first].offset + nodes[n.first].center;
      const size_t right = nodes[n.end - 1].offset + nodes[n.end - 1].center;
      links.append(left - column, ' ');
      size_t child = n.first;
      for (size_t x = left; x <= right; ++x) {
        bool down =
            child < n.end && x == nodes[child].offset + nodes[child].center;
        if (down) {
          ++child;
        }
        if (left == right) {
          links += "│";
        } else if (x == left) {
          links += "┌";
        } else if (x == right) {
          links += "┐";
        } else if (x == center) {
          links += down ? "┼" : "┴";
        } else {
          links += down ? "┬" : "─";
        }
      }
      column = right + 1;
    }
    out << '\n';
    if (!links.empty()) {
      out << style.connector << links << style.reset << '\n';
    }
    first = end;
    end = next;
  }
}
}  // namespace detail

/// Write a breadth-limited subtree. Both root and labels use the supplied
/// numbering.
template <class Reader>
  requires(std::same_as<Reader, RuntimeTraversalContext> ||
           std::same_as<Reader, const RuntimeInspection>)
void write_tree_display(std::ostream& out,
                        Reader& tree,
                        TreeDisplayFormat format,
                        std::optional<size_t> root = {},
                        size_t max_nodes = 50,
                        TreeTextStyle style = {}) {
  if (!max_nodes) {
    throw std::invalid_argument("max_nodes must be positive");
  }
  constexpr bool is_part = std::same_as<Reader, const RuntimeInspection>;
  std::vector<detail::DisplayNode> nodes;
  auto append = [&](size_t id) {
    auto label = std::to_string(id);
    bool incomplete = false;
    if constexpr (is_part) {
      incomplete = !tree.children_complete(id);
      if (format == TreeDisplayFormat::kText && incomplete) {
        label += '*';
      }
    }
    nodes.push_back({id, std::move(label), incomplete});
  };
  size_t remaining = max_nodes;
  if constexpr (is_part) {
    if (root) {
      append(*root);
      --remaining;
    } else {
      const size_t roots = tree.root_count();
      auto count = std::min(roots, remaining);
      for (size_t i = 0; i < count; ++i) {
        append(tree.node_at(i));
      }
      remaining -= count;
      if (count < roots) {
        nodes.push_back({{}, "..."});
      }
    }
  } else {
    if (root && *root >= tree.size()) {
      throw std::out_of_range("Invalid subtree root");
    }
    if (!root) {
      root = tree.root();
    }
    if (root) {
      append(*root);
      --remaining;
    }
  }
  const auto root_count = nodes.size();
  for (size_t i = 0; i < nodes.size(); ++i) {
    const auto id = nodes[i].id;
    if (!id) {
      continue;
    }
    const size_t degree = tree.degree(*id);
    const size_t count = std::min(degree, remaining);
    nodes[i].first = nodes.size();
    for (size_t j = 0; j < count; ++j) {
      append(tree.child(*id, j));
    }
    if (count < degree) {
      nodes.push_back({{}, "..."});
    }
    nodes[i].end = nodes.size();
    remaining -= count;
  }

  detail::render_tree_display(out, nodes, root_count, format, style);
}
inline void write_tree_display(std::ostream& out,
                               const RuntimeTree& tree,
                               TreeDisplayFormat format,
                               std::optional<size_t> root = {},
                               size_t max_nodes = 50,
                               TreeTextStyle style = {}) {
  auto context = tree.traversal_context(NavigationUse::kSinglePass);
  write_tree_display(out, context, format, root, max_nodes, style);
}
}  // namespace pixie::adapters
