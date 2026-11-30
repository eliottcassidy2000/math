// Polynomial census of the one-sided-persistent order-13 Hamilton frames.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

using Poly = std::array<int64_t, 8>;
constexpr int n = 12;

bool augment(int source, const std::array<int, n>& arcs,
             std::array<int, n>& mate, int& visited) {
    for (int targets = arcs[source]; targets; targets &= targets - 1) {
        int j = __builtin_ctz(targets);
        if (visited & (1 << j)) continue;
        visited |= 1 << j;
        if (mate[j] < 0 || augment(mate[j], arcs, mate, visited)) {
            mate[j] = source;
            return true;
        }
    }
    return false;
}

int main() {
    std::vector<std::array<Poly, n>> paths(1 << n);
    for (int mask = 0; mask < (1 << 11); ++mask) {
        auto arc = [mask](int a, int b) {
            int d = std::abs(a - b);
            bool backward = d >= 2 && (mask & (1 << (d - 2)));
            return (a < b) != backward;
        };
        // Mirror-identical Hamilton counts and cut ranks account for roots 7..12.
        for (int root = 0; root <= 6; ++root) {
            std::array<int, n> out{}, ret{};
            int left = 0;
            for (int i = 0; i < n; ++i) {
                int a = i + (i >= root);
                if (arc(a, root)) left |= 1 << i;
                for (int j = 0; j < n; ++j)
                    if (i != j && arc(a, j + (j >= root))) out[i] |= 1 << j;
            }
            int right = ((1 << n) - 1) ^ left;
            if (std::min(__builtin_popcount(left), __builtin_popcount(right)) < 5)
                continue;
            std::array<int, n> mate;
            mate.fill(-1);
            int matching = 0;
            for (int i = 0; i < n; ++i) if (right & (1 << i)) {
                ret[i] = out[i] & left;
                int visited = 0;
                matching += augment(i, ret, mate, visited);
            }
            if (matching < 5) continue;
            std::fill(paths.begin(), paths.end(), std::array<Poly, n>{});
            for (int i = 0; i < n; ++i)
                paths[1 << i][i][(right >> i) & 1] = 1;
            for (int used = 1; used < (1 << n) - 1; ++used) {
                int available = ((1 << n) - 1) ^ used;
                for (int ends = used; ends; ends &= ends - 1) {
                    int i = __builtin_ctz(ends);
                    const Poly& old = paths[used][i];
                    int eligible = left & (1 << i) ? right : 0;
                    for (int next = available & (out[i] | eligible); next; next &= next - 1) {
                        int j = __builtin_ctz(next);
                        Poly& add = paths[used | (1 << j)][j];
                        if (!(eligible & (1 << j))) {
                            for (int k = 0; k <= 7; ++k) add[k] += old[k];
                        } else {
                            for (int k = 1; k <= 7; ++k) add[k] += old[k-1];
                            if (!(out[i] & (1 << j)))
                                for (int k = 0; k <= 7; ++k) add[k] -= old[k];
                        }
                    }
                }
            }
            Poly result{};
            for (int i = 0; i < n; ++i) {
                int shift = (left >> i) & 1;
                for (int k = shift; k <= 7; ++k)
                    result[k] += paths.back()[i][k-shift];
            }
            std::cout << mask << ' ' << root << ' ' << __builtin_popcount(left)
                      << ' ' << matching;
            for (auto a : result) std::cout << ' ' << a;
            std::cout << '\n';
        }
    }
}
