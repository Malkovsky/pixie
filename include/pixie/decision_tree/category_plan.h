#pragma once

#include <algorithm>
#include <array>
#include <bitset>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <span>
#include <stdexcept>
#include <vector>

namespace pixie::decision_tree {

/// Encodes one feature's accepted sets as windows in shared permutations.
/// For predicate i, subtract base[i] from the translated rank in permutation[i]
/// using unsigned arithmetic. Accept iff the difference is below bits and the
/// corresponding bit in bitmap[i] is set. Reject IDs outside the table.
struct CategoryPlan {
  unsigned count = 0;
  /// [original ID * count + permutation], through the largest ID inclusive.
  /// Each column ranks the union from zero; absent IDs map to 256.
  std::vector<std::uint16_t> translations;
  std::vector<unsigned> permutation, base;
  std::vector<std::uint64_t> bitmap;

  /// Requires nonempty input and sets, 16-bit IDs, bits in [1,64] and budget
  /// in [1,256] (invalid_argument). Repeated IDs count once. Throws
  /// length_error for more than 256 distinct IDs or a set wider than bits, and
  /// runtime_error if the greedy cover exceeds budget. zero_base restricts
  /// windows to prefixes.
  CategoryPlan(std::span<const std::vector<std::uint32_t>> sets,
               unsigned bits,
               unsigned budget,
               bool zero_base = false) {
    if (sets.empty() || !bits || bits > 64 || !budget || budget > 256) {
      throw std::invalid_argument("Invalid category plan dimensions");
    }
    std::vector<unsigned> index;
    std::vector<unsigned> ids;
    std::vector<Mask> masks(sets.size());
    for (std::size_t i = 0; i < sets.size(); ++i) {
      if (sets[i].empty()) {
        throw std::invalid_argument("Empty category set");
      }
      for (auto id : sets[i]) {
        if (id > 65535) {
          throw std::invalid_argument("Category ID exceeds 16 bits");
        }
        if (id >= index.size()) {
          index.resize(id + 1, 256);
        }
        if (index[id] == 256) {
          if (ids.size() == 256) {
            throw std::length_error("Too many distinct categories");
          }
          index[id] = static_cast<unsigned>(ids.size());
          ids.push_back(id);
        }
        masks[i].set(index[id]);
      }
      if (masks[i].count() > bits) {
        throw std::length_error("Category set exceeds bitmap width");
      }
    }

    permutation.resize(sets.size());
    base.resize(sets.size());
    bitmap.resize(sets.size());
    std::vector<std::size_t> pending(sets.size());
    std::iota(pending.begin(), pending.end(), std::size_t{0});
    std::stable_sort(pending.begin(), pending.end(), [&](auto a, auto b) {
      return masks[a].count() > masks[b].count();
    });
    std::vector<Ranks> columns;
    while (!pending.empty()) {
      if (count == budget) {
        throw std::runtime_error("Category permutation budget exhausted");
      }
      // Seed with the widest remaining set. Prefer overlap, breaking ties
      // by width and then input order. Each extension adds at least one ID.
      Window window;
      window.append(masks[pending.front()], bits);
      while (window.order.size() < ids.size()) {
        const Mask* best = nullptr;
        std::size_t score = 0;
        for (auto i : pending) {
          const Mask& set = masks[i];
          const auto overlap = (window.used & set).count();
          if ((!best || overlap > score) && overlap < set.count() &&
              window.fits(set, bits, zero_base)) {
            score = overlap;
            best = &set;
          }
        }
        if (!best) {
          break;
        }
        window.append(*best, bits);
      }
      // The completed permutation may also cover sets we didn't select.
      const auto rank = window.finish(ids.size());
      columns.push_back(rank);
      for (auto i : pending) {
        unsigned lo = zero_base ? 0 : 256, hi = 0;
        for (auto id : sets[i]) {
          const unsigned r = rank[index[id]];
          lo = std::min(lo, r);
          hi = std::max(hi, r);
        }
        if (hi - lo < bits) {
          permutation[i] = count;
          base[i] = lo;
          for (auto id : sets[i]) {
            bitmap[i] |= std::uint64_t{1} << (rank[index[id]] - lo);
          }
        }
      }
      std::erase_if(pending, [&](auto i) { return bitmap[i] != 0; });
      ++count;
    }
    translations.assign(index.size() * count, 256);
    for (std::size_t i = 0; i < ids.size(); ++i) {
      for (unsigned p = 0; p < count; ++p) {
        translations[ids[i] * count + p] = columns[p][i];
      }
    }
  }

 private:
  using Mask = std::bitset<256>;
  using Ranks = std::array<std::uint16_t, 256>;

  // Slide right just enough to fit the growing union. An ID's first window
  // fixes its deadline and its last window fixes its earliest legal rank.
  struct Window {
    Mask used;
    std::vector<unsigned> order;
    std::array<unsigned, 256> first{}, end{};

    bool fits(const Mask& set, unsigned bits, bool zero_base) const {
      const unsigned size = static_cast<unsigned>((used | set).count());
      if (size <= bits) {
        return true;
      }
      return !zero_base && place(set, size - bits, nullptr);
    }

    void append(const Mask& set, unsigned bits) {
      const unsigned limit =
          std::max(bits, static_cast<unsigned>((used | set).count()));
      for (unsigned i = 0; i < 256; ++i) {
        if (set[i]) {
          if (!used[i]) {
            order.push_back(i);
            end[i] = limit;
          }
          first[i] = limit - bits;
        }
      }
      used |= set;
    }

    // In deadline order, take the first free legal slot. New IDs can always
    // occupy the fresh slots at the right, so only check existing IDs here.
    bool place(const Mask& set, unsigned start, Ranks* rank) const {
      Mask taken;
      for (unsigned i : order) {
        unsigned r = set[i] ? start : first[i];
        while (r < end[i] && taken[r]) {
          ++r;
        }
        if (r >= end[i]) {
          return false;
        }
        taken.set(r);
        if (rank) {
          (*rank)[i] = static_cast<std::uint16_t>(r);
        }
      }
      return true;
    }

    Ranks finish(std::size_t size) const {
      Ranks rank{};
      place({}, 0, &rank);
      auto next = static_cast<std::uint16_t>(order.size());
      for (unsigned i = 0; i < size; ++i) {
        if (!used[i]) {
          rank[i] = next++;
        }
      }
      return rank;
    }
  };
};

}  // namespace pixie::decision_tree
