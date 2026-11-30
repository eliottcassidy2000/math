// Compile with c++ -O3 -std=c++17 TRIANGULAR.cpp -o /tmp/domino-fibres
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <utility>
#include <vector>

using Count = std::int64_t;
using Mask = unsigned;
int first(Mask bits) { return __builtin_ctz(bits); }

struct Witness {
    int order;
    Mask starts;
    int left;
    int right;
};

int main() {
    std::map<std::pair<Count, Count>, Witness> unit_edges;
    for (int n = 3; n <= 14; ++n) {
        const Mask full = (1U << n) - 1;
        const auto index = [n](Mask subset, int last) { return subset * n + last; };
        std::vector<Count> end((full + 1) * n), start(end.size());
        std::map<Count, int> fibres;
        std::map<Count, int> merged;
        int classes = 0, total = 0, blue_total = 0;
        for (Mask board = 0; board < (1U << (n - 2)); ++board) {
            if (board & (board << 1)) continue;
            ++classes;
            std::vector<Mask> out(n), in(n);
            for (int i = 0; i < n; ++i) {
                for (int j = i + 1; j < n; ++j) {
                    int a = i, b = j;
                    if (j == i + 2 && ((board >> i) & 1)) std::swap(a, b);
                    out[a] |= 1U << b;
                    in[b] |= 1U << a;
                }
            }
            for (Mask s = 1; s <= full; ++s) {
                for (Mask ends = s; ends; ends &= ends - 1) {
                    int v = first(ends);
                    Mask rest = s ^ (1U << v);
                    Count ending = !rest, starting = !rest;
                    for (Mask q = rest & out[v]; q; q &= q - 1)
                        starting += start[index(rest, first(q))];
                    for (Mask q = rest & in[v]; q; q &= q - 1)
                        ending += end[index(rest, first(q))];
                    end[index(s,v)] = ending;
                    start[index(s,v)] = starting;
                }
            }
            Count h = 0, expected = 1, aut = 1;
            Mask reflection = 0;
            for (int i = 0; i < n; ++i) {
                h += end[index(full, i)];
                if (!(board & (1U << i))) continue;
                reflection |= 1U << (n - 3 - i);
                expected *= 3;
                bool isolated = !(board & (4U << i)) &&
                                (i < 2 || !(board & (1U << (i - 2))));
                if (isolated) aut *= 3;
            }
            assert(h == expected);
            Count fibre = h / aut;
            ++fibres[fibre];
            total += fibre;
            if (board <= reflection) ++merged[(board == reflection ? 1 : 2) * fibre];
            if (board == reflection) {
                int blue = 1;
                for (Count remain = fibre; remain >= 9; remain /= 9) blue *= 3;
                blue_total += blue;
            }
            // M[i,j] counts ordered nonempty covers of the vertex set by
            // a first path ending at i and a second path starting at j.
            std::vector<Count> covers(n * n);
            for (Mask left = 1; left < full; ++left) {
                Mask right = full ^ left;
                for (Mask a = left; a; a &= a - 1) {
                    int i = first(a);
                    Count left_paths = end[index(left, i)];
                    if (!left_paths) continue;
                    for (Mask b = right; b; b &= b - 1) {
                        int j = first(b);
                        covers[n * i + j] += left_paths * start[index(right, j)];
                    }
                }
            }
            for (int i = 0; i < n; ++i) {
                for (Mask b = out[i]; b; b &= b - 1) {
                    int j = first(b);
                    Count gain = covers[n*j+i] - covers[n*i+j];
                    if (std::abs(gain) == 2)
                        unit_edges.emplace(std::make_pair(h, gain), Witness{n, board, i, j});
                }
            }
        }
        if (n <= 10) {
            std::cout << "order " << n << ", classes " << classes
                      << ", presentations " << total << ", blue " << blue_total << "; merged";
            for (auto entry : merged) std::cout << " " << entry.first << "x" << entry.second;
            std::cout << "\n";
        }
    }
    for (const auto& edge : unit_edges) {
        const auto& [key, witness] = edge;
        std::cout << "H=" << key.first << " gain=" << key.second << " first at "
                  << witness.order << " board " << witness.starts << " arc "
                  << witness.left << "->" << witness.right << "\n";
    }
}
