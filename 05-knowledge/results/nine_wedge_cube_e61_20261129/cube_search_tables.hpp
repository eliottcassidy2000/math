#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <numeric>
#include <vector>

using Word = std::uint64_t;
using Table = std::vector<int>;

int edge_bit(int i, int j) {
    if (i > j) std::swap(i, j);
    return 1 << (j*(j-1)/2 + i);
}

struct Relabel {
    int representative;
    std::vector<int> destination;
};

// The first word in each isomorphism class is its representative.
std::vector<Relabel> classify(int n) {
    int limit = 1 << (n*(n-1)/2);
    std::vector<Relabel> records(limit, {-1, {}});
    for (int word = 0; word < limit; ++word) {
        if (records[word].representative >= 0) continue;
        std::vector<int> p(n);
        std::iota(p.begin(), p.end(), 0);
        do {
            int image = 0;
            for (int i = 0; i < n; ++i) {
                for (int j = i+1; j < n; ++j) {
                    bool reversed = word & edge_bit(i,j);
                    if (reversed != (p[i] > p[j])) image |= edge_bit(p[i],p[j]);
                }
            }
            records[image] = {word,p};
        } while (std::next_permutation(p.begin(), p.end()));
    }
    return records;
}

Table contact_heights(int core, int outside, int core_size, int m) {
    int n = core_size+m;
    int limit = 1 << (core_size*m);
    Table spectrum(limit);
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    do {
        int constrained = 0, must_reverse = 0;
        bool possible = true;
        for (int i = 1; i < n; ++i) {
            int u = order[i-1], v = order[i];
            int lo = std::min(u,v), hi = std::max(u,v);
            if (hi < core_size) {
                possible = bool(core & edge_bit(lo,hi)) == (u>v);
            } else if (lo >= core_size) {
                possible = bool(outside & edge_bit(lo-core_size,hi-core_size)) == (u>v);
            } else {
                int contact = 1 << (core_size*(hi-core_size)+lo);
                constrained |= contact;
                if (u>v) must_reverse |= contact;
            }
            if (!possible) break;
        }
        if (!possible) continue;
        int weight = 1 << (n-1-__builtin_popcount(static_cast<unsigned>(constrained)));
        for (int s = constrained;; s = (s-1)&constrained) {
            bool negative = __builtin_parity(static_cast<unsigned>(s & must_reverse));
            spectrum[s] += negative ? -weight : weight;
            if (!s) break;
        }
    } while (std::next_permutation(order.begin(), order.end()));
    for (int step = 1; step < limit; step *= 2) {
        for (int first = 0; first < limit; first += 2*step) {
            for (int i = first; i < first+step; ++i) {
                int a = spectrum[i], b = spectrum[i+step];
                spectrum[i] = a+b;
                spectrum[i+step] = a-b;
            }
        }
    }
    for (int& h : spectrum) {
        assert(h % (1 << (n-1)) == 0);
        h >>= n-1;
        assert(h > 0 && h <= UINT16_MAX && h%2 == 1);
    }
    return spectrum;
}

