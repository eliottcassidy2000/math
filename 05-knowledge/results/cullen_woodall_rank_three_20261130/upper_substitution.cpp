// Read every representative from gentourng (default format) for the given order.
#include <array>
#include <iostream>
#include <stdexcept>
#include <string>

using Rows = std::array<int, 10>;

int paths(const Rows& out, int n) {
    static int ends[1024][10];
    const int full = (1 << n) - 1;
    for (int set = 1; set <= full; ++set) {
        for (int bits = set; bits; bits &= bits - 1) {
            const int last = __builtin_ctz(bits);
            const int rest = set ^ (1 << last);
            int total = (rest == 0);
            for (int choices = rest & ~out[last]; choices; choices &= choices - 1)
                total += ends[rest][__builtin_ctz(choices)];
            ends[set][last] = total;
        }
    }
    int height = 0;
    for (int last = 0; last < n; ++last) height += ends[full][last];
    return height;
}

Rows read_rows(const std::string& word, int n) {
    if (static_cast<int>(word.size()) != n*(n-1)/2)
        throw std::runtime_error("unexpected generator word length");
    Rows rows{};
    int index = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            const char c = word[index++];
            if (c == '1') rows[i] |= 1 << j;
            else if (c == '0') rows[j] |= 1 << i;
            else throw std::runtime_error("unexpected generator symbol");
        }
    }
    return rows;
}

Rows transitive_double(Rows rows, int n, int site) {
    rows[n] = rows[site];
    for (int i = 0; i < n; ++i)
        if (i == site || (rows[i] & (1 << site))) rows[i] |= 1 << n;
    return rows;
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    const int n = std::stoi(argv[1]);
    if (n < 2 || n > 9) return 2;
    const int expected[][4] = {
        {0,0,0,0}, {0,0,0,0}, {1,0,0,0}, {2,0,0,0}, {4,0,0,0},
        {12,0,0,0}, {56,0,0,0}, {456,10,4,0}, {6880,73,12,0},
        {191536,465,48,0}
    };
    int total = 0, seeds = 0, flips = 0, passes = 0;
    std::string word;
    while (std::cin >> word) {
        ++total;
        const Rows low = read_rows(word, n);
        const int height = paths(low, n);
        if ((height + 7) % 84 != 0) continue;
        const int power = (height + 7) / 84;
        if ((power & (power - 1)) != 0) continue;
        const int g = 42 * power;
        ++seeds;
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                Rows high = low;
                high[i] ^= 1 << j;
                high[j] ^= 1 << i;
                if (paths(high, n) != height + 14) continue;
                ++flips;
                for (int site = 0; site < n; ++site) {
                    if (site == i || site == j) continue;
                    if (paths(transitive_double(low, n, site), n+1) != 4*g-7)
                        continue;
                    if (paths(transitive_double(high, n, site), n+1) == 4*g+7)
                        ++passes;
                }
            }
        }
    }
    std::cout << n << ' ' << total << ' ' << seeds << ' ' << flips << ' ' << passes << '\n';
    const int observed[] = {total, seeds, flips, passes};
    for (int i = 0; i < 4; ++i) if (expected[n][i] != observed[i]) return 1;
    return 0;
}
