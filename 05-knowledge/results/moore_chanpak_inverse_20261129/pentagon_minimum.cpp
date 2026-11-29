// Read nauty upper-triangle ASCII words of strong tournaments of orders 8 and 9.
// Every order-9 word of height at most 149 is also extended to order 10.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using Rows = std::array<int, 10>;

int path_count(const Rows &out, int n) {
    const int all = (1 << n) - 1;
    int paths[1 << 10][10] = {};
    for (int i = 0; i < n; ++i)
        paths[1 << i][i] = 1;
    for (int seen = 1; seen < all; ++seen) {
        for (int ends = seen; ends; ends &= ends - 1) {
            const int i = __builtin_ctz(ends);
            if (!paths[seen][i])
                continue;
            for (int next = out[i] & ~seen; next; next &= next - 1) {
                const int bit = next & -next;
                paths[seen | bit][__builtin_ctz(bit)] += paths[seen][i];
            }
        }
    }
    int total = 0;
    for (int i = 0; i < n; ++i)
        total += paths[all][i];
    return total;
}

void odd_cycles(const Rows &out, int start, int last, int seen, int length,
                std::vector<int> &supports) {
    if (length >= 3 && length % 2 && (out[last] & (1 << start)))
        supports.push_back(seen);
    // Start at the least site of the cycle.
    for (int next = out[last] & ~seen & ~((2 << start) - 1); next; next &= next - 1) {
        const int bit = next & -next;
        odd_cycles(out, start, __builtin_ctz(bit), seen | bit, length + 1, supports);
    }
}

bool contains_pentagon(const Rows &out, int n) {
    std::vector<int> cycles;
    for (int i = 0; i < n; ++i)
        odd_cycles(out, i, i, 1 << i, 1, cycles);
    const int count = static_cast<int>(cycles.size());
    auto disjoint = [&](int a, int b) { return !(cycles[a] & cycles[b]); };
    // C5 is self-complementary. Trace the induced cycle in the disjointness graph.
    for (int a = 0; a < count; ++a)
        for (int b = a + 1; b < count; ++b) if (disjoint(a,b))
            for (int c = a + 1; c < count; ++c) if (disjoint(b,c) && !disjoint(a,c))
                for (int d = a + 1; d < count; ++d)
                    if (disjoint(c,d) && !disjoint(a,d) && !disjoint(b,d))
                        for (int e = b + 1; e < count; ++e)
                            if (disjoint(d,e) && disjoint(e,a) && !disjoint(e,b) && !disjoint(e,c))
                                return true;
    return false;
}

int main() {
    std::array<int, 11> examined{}, minima;
    minima.fill(std::numeric_limits<int>::max());
    int short_nine = 0;
    auto examine = [&](const Rows &out, int n) {
        ++examined[n];
        const int h = path_count(out, n);
        if (h <= 149 && h < minima[n] && contains_pentagon(out, n))
            minima[n] = h;
        return h;
    };
    std::string word;
    while (std::cin >> word) {
        const int n = word.size() == 28 ? 8 : 9;
        assert(static_cast<int>(word.size()) == n * (n - 1) / 2);
        Rows out{};
        int k = 0;
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j) {
                if (word[k++] == '1')
                    out[i] |= 1 << j;
                else
                    out[j] |= 1 << i;
            }
        const int h = examine(out, n);
        if (n == 9 && h <= 149) {
            ++short_nine;
            for (int mask = 0; mask < 512; ++mask) {
                Rows ext = out;
                for (int i = 0; i < 9; ++i) {
                    if (mask & (1 << i))
                        ext[i] |= 1 << 9;
                    else
                        ext[9] |= 1 << i;
                }
                examine(ext, 10);
            }
        }
    }
    assert(short_nine == 200 && examined[8] == 6008 && examined[9] == 178133);
    assert(examined[10] == 102400 && minima[8] == 149);
    assert(minima[9] > 149 && minima[10] >= 149);
    for (int n : {8, 9, 10})
        std::cout << n << " tested " << examined[n] << " minimum through 149 "
                  << (minima[n] == std::numeric_limits<int>::max() ? "none" : std::to_string(minima[n]))
                  << '\n';
}
