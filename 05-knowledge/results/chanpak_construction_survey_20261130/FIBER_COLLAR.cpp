// Exhaust the strong classes of height 827, testing a once-collared port.
#include "../nine_wedge_cube_e61_20261129/cube_search_ears.hpp"
#include <nauty/nautinv.h>
#include <cstdlib>
#include <iostream>
#include <map>
#include <stdexcept>

Table canonical_rows(const Table& rows) {
    int n = rows.size();
    if (n > 14) throw std::runtime_error("past the strong ceiling");
    graph g[14] = {}, canon[14];
    int lab[14], partition[14], orbits[14];
    for (int i = 0; i < n; ++i) {
        for (int j = rows[i]; j; j &= j - 1) ADDONEARC(g, i, first(j), 1);
    }
    static DEFAULTOPTIONS_DIGRAPH(options);
    options.getcanon = TRUE;
    statsblk stats;
    densenauty(g, lab, partition, orbits, &options, &stats, 1, n, canon);
    Table result(n);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            if (ISELEMENT(canon + i, j)) result[i] |= 1 << j;
        }
    }
    return result;
}

bool guarded(const Table& rows, int v, int full) {
    int in = full ^ rows[v] ^ (1 << v);
    int starts = 0, ends = 0;
    for (int t = rows[v]; t; t &= t - 1) {
        int crossings = rows[first(t)] & in;
        if (crossings) {
            ++starts;
            ends |= crossings;
        }
    }
    return starts <= 1 || __builtin_popcount(static_cast<unsigned>(ends)) <= 1;
}

int main() {
    constexpr int target = 827, slope = 518;
    std::map<Table, int> classes{{canonical_rows({2, 4, 1}), 3}};
    int matches = 0, total_strong = 0, total_guarded = 0, best_error = target;
    for (int n = 3; !classes.empty(); ++n) {
        std::map<Table, int> next;
        int full = (1 << n) - 1, strong = 0, guarded_roots = 0;
        for (const auto& [rows, h] : classes) {
            auto heights = contact_heights_from_rows(rows);
            if (heights[0] != h) throw std::runtime_error("parent height");
            if (h == target) {
                ++strong;
                for (int v = 0; v < n; ++v) {
                    if (!guarded(rows, v, full)) continue;
                    ++guarded_roots;
                    // The duplicate of v loses to v and to every in-neighbor of v.
                    int doubled = heights[full ^ rows[v]];
                    if ((doubled - h) % 2) throw std::runtime_error("slot coefficient");
                    int b = (doubled - h) / 2;
                    best_error = std::min(best_error, std::abs(b - slope));
                    if (b == slope) ++matches;
                }
            }
            for (int mask = 1; mask < full; ++mask) {
                if (heights[mask] > target) continue;
                if (heights[mask] <= h) throw std::runtime_error("strong extension monotonicity");
                Table child = rows;
                for (int sites = mask; sites; sites &= sites - 1) child[first(sites)] |= 1 << n;
                child.push_back(full ^ mask);
                auto it = next.emplace(canonical_rows(child), heights[mask]).first;
                if (it->second != heights[mask]) throw std::runtime_error("canonical height");
            }
        }
        std::cout << n << " capped " << classes.size() << " at_target " << strong
                  << " guarded " << guarded_roots << std::endl;
        total_strong += strong;
        total_guarded += guarded_roots;
        classes = std::move(next);
    }
    std::cout << "strong " << total_strong << " guarded " << total_guarded
              << " matches " << matches << " nearest_slope_error " << best_error << std::endl;
    return matches == 0 && best_error == 1 ? 0 : 1;
}
