// Enumerate labelled extensions of the four fixed sites in CARRIER.md.
// c++ -O3 -std=c++17 extension_scan.cpp -o /tmp/cw-extensions && /tmp/cw-extensions
#include <array>
#include <cassert>
#include <iostream>
#include <utility>
#include <vector>

using Rows = std::array<int, 9>;

void orient(Rows& rows, int tail, int head) {
    rows[tail] |= 1 << head;
}

void reverse_arc(Rows& rows, int a, int b) {
    rows[a] ^= 1 << b;
    rows[b] ^= 1 << a;
}

int paths(const Rows& rows, int order) {
    int by_end[512][9];
    int all = (1 << order) - 1;
    for (int set = 1; set <= all; ++set) {
        for (int ends = set; ends; ends &= ends - 1) {
            int v = __builtin_ctz(ends);
            int earlier = set ^ (1 << v);
            int count = earlier == 0;
            for (int p = earlier & ~rows[v]; p; p &= p - 1)
                count += by_end[earlier][__builtin_ctz(p)];
            by_end[set][v] = count;
        }
    }
    int total = 0;
    for (int v = 0; v < order; ++v) total += by_end[all][v];
    return total;
}

Rows two_spacers(Rows rows, int order) {
    int first = order - 1, second = order;
    rows[second] = rows[first];
    orient(rows, first, second);
    for (int i = 0; i < first; ++i)
        if (rows[i] & (1 << first)) orient(rows, i, second);
    return rows;
}

void scan(int added, int expected_first) {
    int order = 5 + added, block = order - 1;
    Rows rows{};
    for (auto [tail, head] : std::vector<std::pair<int,int>>{
             {0,1}, {1,2}, {0,2}, {3,0}, {3,1}, {2,3},
             {0,block}, {1,block}, {2,block}, {block,3}})
        orient(rows, tail, head);
    std::vector<std::pair<int,int>> free_arcs;
    for (int v = 4; v < block; ++v) {
        for (int u = 0; u < v; ++u) free_arcs.emplace_back(u, v);
        free_arcs.emplace_back(v, block);
    }
    for (auto [u, v] : free_arcs) orient(rows, u, v);
    int cases = 1 << free_arcs.size(), first_pass = 0, second_pass = 0;
    for (int i = 0; i < cases; ++i) {
        if (i) {
            // Consecutive binary-reflected Gray words differ at this index.
            auto [u, v] = free_arcs[__builtin_ctz(i)];
            reverse_arc(rows, u, v);
        }
        int low = paths(rows, order);
        if ((low + 7) % 42) continue;
        int power = (low + 7) / 42;
        if (!power || (power & (power - 1))) continue;
        Rows high = rows;
        reverse_arc(high, 0, 2);
        if (paths(high, order) != low + 14) continue;
        ++first_pass;
        int center = 2 * (low + 7);
        if (paths(two_spacers(rows, order), order + 1) == center - 7 &&
            paths(two_spacers(high, order), order + 1) == center + 7)
            ++second_pass;
    }
    std::cout << added << " sites, " << cases << " assignments, "
              << first_pass << " at width one, " << second_pass << " at both widths\n";
    assert(first_pass == expected_first && second_pass == 0);
}

int main() {
    std::array<int,4> first{0,0,4,30};
    for (int k = 0; k <= 3; ++k) scan(k, first[k]);
}
