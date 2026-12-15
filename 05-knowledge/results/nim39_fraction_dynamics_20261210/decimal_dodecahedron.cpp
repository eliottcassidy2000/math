// c++ -std=c++17 -O3 decimal_dodecahedron.cpp -o /tmp/decimal-dodeca
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

// The total number of binary trees on 20 named leaves is 37!! < 2^73.
using Count = unsigned __int128;
constexpr int n = 20, N = 1 << n;
std::array<int,n> neighbors{};

void edge(int i, int j) {
    neighbors[i] |= 1 << j;
    neighbors[j] |= 1 << i;
}

int width(int s) {
    std::array<int,n+1> basis{};
    int rank = 0;
    for (int t = s; t; t &= t-1) {
        int v = (neighbors[__builtin_ctz(t)] & ~s) | N;
        while (v) {
            int k = __builtin_ctz(v);
            if (basis[k]) {
                v ^= basis[k];
            } else {
                basis[k] = v;
                ++rank;
                break;
            }
        }
    }
    return rank - 1;
}

int main() {
    // G(10,2), with the outer ring numbered 0..9.
    for (int i = 0; i < 10; ++i) {
        edge(i, (i+1)%10);
        edge(i, i+10);
        edge(i+10, (i+2)%10+10);
    }
    std::vector<int> cost(N);
    for (int s = 1; s < N; ++s) cost[s] = width(s);
    for (int w : {3,4}) {
        std::vector<Count> trees(N);
        std::array<int,n+1> sizes{};
        for (int s = 1; s < N; ++s) {
            if (cost[s] > w) continue;
            if (!(s & (s-1))) {
                trees[s] = 1;
            } else {
                // Descending submasks. Choose the side with the largest leaf.
                for (int u = (s-1)&s; u > (s^u); u = (u-1)&s)
                    trees[s] += trees[u]*trees[s^u];
            }
            if (trees[s]) ++sizes[__builtin_popcount(s)];
        }
        std::cout << "budget " << w << ", attainable subsets by size 1..20\n";
        for (int i = 1; i <= n; ++i) std::cout << sizes[i] << ' ';
        std::cout << '\n';
        if (w == 3) {
            for (int i = 5; i <= n; ++i) assert(!sizes[i]);
        } else {
            assert(sizes[10] == 12);
            for (int i : {7,8,9,11,12,13}) assert(!sizes[i]);
            assert(trees[N-1] == Count(98693908110000ULL));
        }
        std::cout << "trees " << uint64_t(trees[N-1]) << '\n';
    }
}
