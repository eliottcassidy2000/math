// Exhaust the inverse-pairs of primitive roots on the specified small prime clocks.
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

using Board = std::vector<unsigned>;

std::int64_t path_count(const Board& outgoing) {
    const unsigned n = outgoing.size();
    const unsigned all = (1U << n) - 1;
    std::vector<std::int64_t> ways((all + 1)*n, 0);
    for (unsigned v = 0; v < n; ++v) ways[(1U << v)*n+v] = 1;
    for (unsigned mask = 1; mask <= all; ++mask) {
        for (unsigned ends = mask; ends; ends &= ends-1) {
            const unsigned last = __builtin_ctz(ends);
            const auto count = ways[mask*n + last];
            for (unsigned next = outgoing[last] & ~mask; next; next &= next-1) {
                const unsigned bit = next & -next;
                ways[(mask | bit)*n + __builtin_ctz(bit)] += count;
            }
        }
    }
    std::int64_t answer = 0;
    for (unsigned v = 0; v < n; ++v) answer += ways[all*n + v];
    return answer;
}

Board open_boundary(Board rows, int difference) {
    const unsigned tail = rows.size()-difference;
    rows[tail] ^= 1;
    rows[0] ^= 1U << tail;
    return rows;
}

int main() {
    // All counts and partial counts fit in signed 64 bits since 19! does.
    for (const int p : {3,5,7,11,13,17,19}) {
        for (int g = 1; g < p; ++g) {
            std::vector<int> powers;
            int x = 1;
            do {
                powers.push_back(x);
                x = x*g % p;
            } while (x != 1);
            if (static_cast<int>(powers.size()) != p-1 || g > powers.back()) continue;
            Board rows(p,0);
            for (int i = 0; i < p; ++i) {
                for (int j = 0; j < (p-1)/2; ++j) rows[i] |= 1U << ((i+powers[j])%p);
            }
            int last = powers[(p-3)/2];
            std::cout << p << ' ' << g << ' ' << powers.back() << ' '
                      << path_count(rows) << ' ' << path_count(open_boundary(rows,1))
                      << ' ' << path_count(open_boundary(rows,last)) << '\n';
        }
    }
}
