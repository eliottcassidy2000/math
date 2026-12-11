// Exact fourth-moment counts for ordinary Collatz parity-code sections.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

using Count = std::int64_t;

struct Row {
    Count classical;
    Count maximum;
    int maximizers;
};

int main() {
    constexpr std::array<Row, 9> expected{{
        {1, 1, 1}, {8, 8, 2}, {64, 64, 8}, {320, 512, 16},
        {1984, 2560, 64}, {10688, 12800, 256}, {56512, 64000, 528},
        {274880, 326144, 16}, {1312960, 1573888, 16}
    }};
    for (int h = 1; h <= 8; ++h) {
        const int n = 1 << h;
        std::vector<int> parity(n), section(n), counts(n);
        for (int x = 0; x < n; ++x) {
            int state = x;
            for (int bit = 0; bit < h; ++bit) {
                parity[x] |= (state & 1) << bit;
                state = (state & 1) ? (3 * state + 1) / 2 : state / 2;
            }
        }
        Row row{};
        for (int a = 1; a < n; a += 2) {
            for (int b = 0; b < n; ++b) {
                for (int x = 0; x < n; ++x)
                    section[x] = parity[(a * x + b) % n];
                Count energy = 0;
                for (int d = 0; d < n; ++d) {
                    std::fill(counts.begin(), counts.end(), 0);
                    for (int x = 0; x < n; ++x) {
                        const int difference = section[x] ^ section[x ^ d];
                        // Incrementing multiplicity c changes its square by 2c+1.
                        energy += 2 * counts[difference] + 1;
                        ++counts[difference];
                    }
                }
                if (a == 1 && b == 0) row.classical = energy;
                if (energy > row.maximum) {
                    row.maximum = energy;
                    row.maximizers = 0;
                }
                if (energy == row.maximum) ++row.maximizers;
            }
        }
        std::cout << h << ' ' << row.classical << ' ' << row.maximum
                  << ' ' << row.maximizers << " / " << Count(n) * n * n << '\n';
        if (row.classical != expected[h].classical ||
            row.maximum != expected[h].maximum ||
            row.maximizers != expected[h].maximizers) return 1;
    }
}
