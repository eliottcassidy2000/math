// Finite local certificates for WAVELET-LIMIT.md, C++17.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <set>
#include <vector>

std::vector<int> parity_table(int bits) {
    std::vector<int> table = {0};
    for (int i = 0; i < bits; ++i) {
        const int half = int(table.size());
        std::vector<int> next(2 * half);
        for (int x = 0; x < half; ++x) {
            next[2*x] = 2*table[x];
            next[2*x+1] = 1 + 2*table[(3*x+2) & (half-1)];
        }
        table.swap(next);
    }
    return table;
}

void five_bit_matches() {
    constexpr int n = 32;
    using Perm = std::array<int,n>;
    const auto q = parity_table(5);
    std::array<std::array<Perm,n>,8> section;
    std::map<Perm,std::set<int>> classes;
    int slope = 1;
    for (int i = 0; i < 8; ++i) {
        for (int b = 0; b < n; ++b) {
            auto& f = section[i][b];
            for (int x = 0; x < n; ++x)
                f[x] = q[(slope*x+b) & (n-1)];
            Perm canonical;
            canonical.fill(n);
            for (int d = 0; d < n; ++d) {
                Perm translated;
                for (int x = 0; x < n; ++x)
                    translated[x] = f[x^d] ^ f[d];
                canonical = std::min(canonical,translated);
            }
            classes[canonical].insert(i);
        }
        slope = 3*slope & (n-1);
    }
    assert(classes.size() == 120);
    for (const auto& entry : classes) assert(entry.second.size() == 1);
    std::array<int,8> best{};
    for (int i = 0; i < 8; ++i) {
        for (int j = 0; j < 8; ++j) {
            for (const auto& f : section[i]) {
                for (const auto& g : section[j]) {
                    for (int d = 0; d < n; ++d) {
                        std::array<int,n> counts{};
                        for (int x = 0; x < n; ++x) ++counts[f[x]^g[x^d]];
                        int& value = best[(j-i+8)%8];
                        value = std::max(value,*std::max_element(counts.begin(),counts.end()));
                    }
                }
            }
        }
    }
    const std::array<int,8> expected{32,24,24,24,28,24,24,24};
    assert(best == expected);
    std::cout << "120 translation classes; maximum matches by ordered slope gap:";
    for (int count : best) std::cout << ' ' << count;
    std::cout << '\n';
}

void shell_minimum(int lower, int width, int expected) {
    const int bits = lower+width;
    const int n = 1<<bits, units = 1<<width;
    const auto q = parity_table(bits);
    std::vector<int> section(n), counts(units);
    int minimum = n;
    int slope = 1;
    do {
        for (int b = 0; b < n; ++b) {
            for (int x = 0; x < n; ++x)
                section[x] = q[(slope*x+b)&(n-1)] >> lower;
            for (int u = 1; u < units; u += 2) {
                std::fill(counts.begin(),counts.end(),0);
                int d = u << lower;
                // Toggling the top raw bit in both addresses keeps the output difference.
                for (int x = 0; x < n/2; ++x)
                    counts[section[x]^section[x^d]] += 2;
                for (int v = 1; v < units; v += 2)
                    minimum = std::min(minimum,counts[v]);
            }
        }
        slope = 3*slope & (n-1);
    } while (slope != 1);
    assert(minimum == expected);
    std::cout << "lower=" << lower << " relative width=" << width
              << " minimum count " << minimum << " of " << n << '\n';
}

void compare_small_components() {
    for (int h = 2; h <= 5; ++h) {
        const int n = 1 << h;
        const auto q = parity_table(h);
        std::vector<int> parent(n);
        for (int i = 0; i < n; ++i) parent[i] = i;
        auto root = [&parent](int x) {
            while (parent[x] != x) {
                parent[x] = parent[parent[x]];
                x = parent[x];
            }
            return x;
        };
        for (int d = 0; d < n; ++d) {
            int first = q[0] ^ q[d];
            for (int x = 1; x < n; ++x)
                parent[root(q[x]^q[x^d])] = root(first);
        }
        auto shell = [](int x) {
            if (x == 0) return 0;
            if (x & 1) return -(x & 3);
            return x & -x;
        };
        for (int x = 0; x < n; ++x)
            for (int y = 0; y < n; ++y)
                assert((root(x) == root(y)) == (shell(x) == shell(y)));
    }
    std::cout << "Common-row output components checked through width 5.\n";
}

int main() {
    compare_small_components();
    five_bit_matches();
    shell_minimum(7,2,176);
    shell_minimum(7,3,56);
    shell_minimum(6,4,16);
}
