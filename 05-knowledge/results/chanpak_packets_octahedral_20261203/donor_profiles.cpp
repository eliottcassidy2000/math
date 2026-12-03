// Exact rooted contact data for a stream of ordinary tournament bitmasks.
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

constexpr int max_order = 13, max_subsets = 1 << max_order;
using Count = std::int64_t;
using Rows = std::array<int, max_order>;
using Endings = std::array<std::array<Count, max_order>, max_subsets>;
Endings ends{}, starts{};
std::array<Count, max_subsets> heights{};

void accumulate(int n, const Rows &allowed, Endings &f, bool totals) {
    for (int mask = 1; mask < (1 << n); ++mask) {
        Count total = 0;
        for (int us = mask; us; us &= us - 1) {
            int u = __builtin_ctz(static_cast<unsigned>(us)), rem = mask ^ (1 << u);
            Count value = !rem;
            for (int vs = allowed[u] & rem; vs; vs &= vs - 1)
                value += f[rem][__builtin_ctz(static_cast<unsigned>(vs))];
            f[mask][u] = value;
            total += value;
        }
        if (totals) heights[mask] = total;
    }
}

#ifndef DONOR_PROFILES_LIBRARY
int main(int argc, char **argv) {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    int n;
    std::uint64_t mask;
    bool individual = argc == 3 && std::string(argv[1]) == "individual";
    std::vector<std::pair<int,int>> receivers;
    if (individual) {
        std::ifstream input(argv[2]);
        int h, r;
        while (input >> h >> r) receivers.emplace_back(h, r);
        if (receivers.empty()) return 3;
    }
    while (std::cin >> n >> mask) {
        // Larger row tables are available to the included ear recursion.
        // The standalone input format uses a 64-bit upper-triangle mask.
        if (n < 1 || n*(n-1)/2 > 64) return 2;
        Rows outgoing{}, incoming{};
        int k = 0, full = (1 << n) - 1;
        for (int i = 0; i < n; ++i) for (int j = i+1; j < n; ++j) {
            bool backward = (mask >> k++) & 1;
            int u = backward ? j : i, v = backward ? i : j;
            outgoing[u] |= 1 << v; incoming[v] |= 1 << u;
        }
        bool strong = true;
        for (const Rows &edges : {outgoing, incoming}) {
            int seen = 0, fresh = 1;
            while (fresh) {
                int v = __builtin_ctz(static_cast<unsigned>(fresh));
                seen |= 1 << v;
                fresh = (fresh | edges[v]) & ~seen;
            }
            strong &= seen == full;
        }
        heights[0] = 1;
        accumulate(n, incoming, ends, true);
        if (argc > 1 && !individual) {
            Count a = heights[full];
            if (!strong || a < 75 || a > 249 || a % 6 != 3) continue;
            bool third = false;
            for (int v = 0; v < n; ++v) third |= 3*ends[full][v] == a;
            if (!third) continue;
        }
        accumulate(n, outgoing, starts, false);
        if (individual) {
            bool hit = false;
            for (int v = 0; v < n && !hit; ++v) {
                Count a = heights[full], e = ends[full][v], b = 0;
                for (int s = 1; s <= full; ++s) if ((s >> v) & 1)
                    b += starts[s][v] * heights[full ^ s];
                for (auto [h, r] : receivers) {
                    Count target = a*h+b*r-e;
                    if (e >= 2 && (target == 211 || target == 421 || target == 1477 || target == 2947)) {
                        hit = true;
                        break;
                    }
                }
            }
            if (!hit) continue;
        } else if (argc > 1) {
            bool hit = false;
            for (int v = 0; v < n; ++v) if (3*ends[full][v] == heights[full]) {
                Count left = 0;
                for (int s = 1; s <= full; ++s) if ((s >> v) & 1)
                    left += starts[s][v] * heights[full ^ s];
                Count p = left + 2*ends[full][v];
                hit |= p == 211 || p == 421;
            }
            if (!hit) continue;
        }
        std::cout << n << ' ' << mask << ' ' << heights[full] << ' ' << strong;
        for (int v = 0; v < n; ++v) {
            Count left = 0, right = 0;
            for (int s = 1; s <= full; ++s) if ((s >> v) & 1) {
                left += starts[s][v] * heights[full ^ s];
                right += ends[s][v] * heights[full ^ s];
            }
            std::cout << ' ' << left << ' ' << ends[full][v] << ' ' << right << ' ' << starts[full][v];
        }
        std::cout << '\n';
    }
}
#endif
