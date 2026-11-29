// Two-vertex extensions of the two 13,963-path tournaments.
// c++ -O3 -std=c++17 petersen_centers.cpp -o /tmp/petersen-centers
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <utility>
#include <vector>

using Rows = std::vector<int>;
using Table = std::vector<std::array<int,12>>;
constexpr int target = 377001;

Rows extended(Rows rows, int mask) {
    int n = rows.size();
    for (int i = 0; i < n; ++i)
        if (!(mask & (1 << i))) rows[i] |= 1 << n;
    rows.push_back(mask);
    return rows;
}

Rows reversed(Rows rows) {
    int full = (1 << rows.size()) - 1;
    for (int i = 0; i < (int)rows.size(); ++i) rows[i] ^= full ^ (1 << i);
    return rows;
}

void flip(Rows& rows, int u, int v) {
    rows[u] ^= 1 << v;
    rows[v] ^= 1 << u;
}

Table path_ends(const Rows& rows) {
    int full = (1 << rows.size()) - 1;
    Table end(full + 1);
    for (int i = 0; i < (int)rows.size(); ++i) end[1 << i][i] = 1;
    for (int s = 1; s < full; ++s) {
        for (int t = s; t; t &= t-1) {
            int i = __builtin_ctz(t), count = end[s][i];
            if (!count) continue;
            for (int u = rows[i] & ~s; u; u &= u-1) {
                int j = __builtin_ctz(u);
                end[s | (1 << j)][j] += count;
            }
        }
    }
    return end;
}

int paths(const Rows& rows) {
    auto counts = path_ends(rows).back();
    return std::accumulate(counts.begin(), counts.end(), 0);
}

std::vector<int> apex_counts(const Rows& rows) {
    int n = rows.size(), full = (1 << n) - 1;
    auto end = path_ends(rows), start = path_ends(reversed(rows));
    int cross[12][12] = {}, incoming[12] = {};
    for (int s = 1; s < full; ++s) {
        for (int a = s; a; a &= a-1) {
            int i = __builtin_ctz(a), count = end[s][i];
            if (!count) continue;
            for (int b = full ^ s; b; b &= b-1) {
                int j = __builtin_ctz(b);
                cross[i][j] += count * start[full ^ s][j];
            }
        }
    }
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) incoming[j] += cross[i][j];
    std::vector<int> h(full + 1);
    h[0] = std::accumulate(end.back().begin(), end.back().end(), 0);
    for (int m = 1; m <= full; ++m) {
        int old = m & (m-1), j = __builtin_ctz(m);
        int gain = start[full][j] - end[full][j] + incoming[j];
        for (int b = old; b; b &= b-1) {
            int i = __builtin_ctz(b);
            gain -= cross[i][j] + cross[j][i];
        }
        h[m] = h[old] + gain;
    }
    return h;
}

void census(const Rows& core, const std::array<int,3>& expected, int min_change,
            std::pair<int,int> band, int height_count, int unit_count) {
    assert(paths(core) == 13963);
    std::array<int,3> frequencies{};
    int nearest = target;
    std::vector<bool> attained(2000000), unit(2000000);
    for (int a = 0; a < 1024; ++a) {
        auto first = extended(core, a);
        auto counts = apex_counts(first);
        for (int b = 0; b < 2048; ++b) {
            int h = counts[b];
            assert(h < (int)attained.size());
            attained[h] = true;
            for (int j = 0; j < 11; ++j)
                if (counts[b ^ (1 << j)] == h + 2) unit[h] = true;
            if (std::abs(h - target) > 2) continue;
            ++frequencies[(h-target+2)/2];
            auto rows = extended(first, b);
            assert(paths(rows) == h);
            if (h != target) continue;
            for (int i = 0; i < 12; ++i) for (int j = i+1; j < 12; ++j) {
                flip(rows, i, j);
                int gap = std::abs(paths(rows) - h);
                if (gap) nearest = std::min(nearest, gap);
                flip(rows, i, j);
            }
        }
    }
    int low = target, high = target;
    while (attained[low - 2]) low -= 2;
    while (attained[high + 2]) high += 2;
    assert(std::make_pair(low, high) == band);
    assert(std::count(attained.begin(), attained.end(), true) == height_count);
    assert(std::count(unit.begin(), unit.end(), true) == unit_count);
    std::cout << "Maximal target band " << low << " to " << high
              << ", total distinct heights " << height_count
              << ", lower heights of one-contact rises of two " << unit_count << "\n";
    assert(frequencies == expected && nearest == min_change);
    std::cout << "Extensions at the three heights:";
    for (int v : frequencies) std::cout << " " << v;
    std::cout << "; minimum positive absolute change at 377001: " << nearest << "\n";
}

int wedge_count(const Rows& r) {
    // The ten 2-subsets of five symbols as bit masks in lexicographic order.
    std::array<int,10> ground{3,5,9,17,6,10,18,12,20,24};
    int score = 0;
    for (int i = 0; i < 10; ++i) {
        int nbr = 0;
        for (int j = 0; j < 10; ++j)
            if (!(ground[i] & ground[j])) nbr |= 1 << j;
        for (int t = nbr & r[i]; t; t &= t-1)
            score += __builtin_popcount(r[__builtin_ctz(t)] & (nbr & ~r[i]));
    }
    return score;
}

std::array<int,5> packing(const Rows& rows) {
    int n = rows.size(), full = (1 << n) - 1;
    std::vector<int> cycles(full + 1);
    for (int root = 0; root < n; ++root) {
        Table paths(full + 1);
        paths[1 << root][root] = 1;
        int smaller = (1 << root) - 1;
        for (int s = 1 << root; s <= full; ++s) {
            if ((s & smaller) || !(s & (1 << root))) continue;
            for (int t = s; t; t &= t-1) {
                int i = __builtin_ctz(t), v = paths[s][i];
                if (!v) continue;
                if ((__builtin_popcount(s) & 1) && (rows[i] & (1 << root)))
                    cycles[s] += v;
                for (int u = rows[i] & ~s & ~smaller; u; u &= u-1) {
                    int j = __builtin_ctz(u);
                    paths[s | (1 << j)][j] += v;
                }
            }
        }
    }
    std::vector<std::array<int,5>> packs(full + 1);
    packs[0][0] = 1;
    for (int s = 1; s <= full; ++s) {
        int v = s & -s;
        packs[s] = packs[s ^ v];
        for (int t = s; t; t = (t-1) & s) {
            if (!(t & v) || !cycles[t]) continue;
            for (int k = 1; k <= n/3; ++k)
                packs[s][k] += cycles[t] * packs[s ^ t][k-1];
        }
    }
    return packs.back();
}

void certificate(const Rows& core, int a, int b, int u, int v, int other) {
    auto before = extended(extended(core, a), b);
    auto after = before;
    flip(after, u, v);
    assert(paths(before) == target && paths(after) == other);
    assert(wedge_count(before) == 20 && wedge_count(after) == 20);
    auto p = packing(before), q = packing(after);
    int weighted = 0;
    std::cout << "Pack difference:";
    for (int k = 1; k <= 4; ++k) {
        std::cout << " " << q[k]-p[k];
        weighted += (1 << k) * (q[k]-p[k]);
    }
    assert(weighted == other - target);
    std::cout << "\n";
    std::cout << "Petersen-sharp physical edge " << target << " -> " << other
              << " on (" << u << "," << v << ")\n";
}

int small_maximum(int n) {
    int maximum = 0, pairs = n*(n-1)/2;
    for (int code = 0; code < (1 << pairs); ++code) {
        Rows rows(n);
        int bit = 0;
        for (int i = 0; i < n; ++i) for (int j = i+1; j < n; ++j, ++bit) {
            if (code & (1 << bit)) rows[i] |= 1 << j;
            else rows[j] |= 1 << i;
        }
        maximum = std::max(maximum, paths(rows));
    }
    return maximum;
}

int main() {
    assert(small_maximum(5) == 15 && small_maximum(6) == 45);
    const Rows first{42,108,113,724,899,472,913,775,527,39};
    const Rows sharp{402,900,841,851,166,143,51,844,624,113};
    census(first, {38,28,40}, 6, {365181,436433}, 160082, 825);
    census(sharp, {36,30,32}, 4, {361283,385961}, 158008, 938);
    certificate({556,225,946,678,75,976,525,81,219,402},
                527, 599, 2, 4, target-2);
    certificate({496,113,51,343,992,904,932,526,646,15},
                208, 1921, 1, 11, target-2);
    certificate({182,584,906,49,230,390,557,842,91,313},
                153, 1816, 4, 9, target+2);
    certificate({684,165,616,402,295,840,795,372,7,410},
                867, 993, 4, 11, target+2);
}
