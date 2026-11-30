// Smallest Hamilton counts on mark-plus-matched-pairs subtournaments.
#include <algorithm>
#include <array>
#include <iostream>
#include <limits>
#include <string>

using Rows = std::array<int,9>;

bool perfect(int remaining, int columns, const Rows& rows) {
    if (!remaining) return true;
    int i = __builtin_ctz(remaining);
    for (int choices = rows[i] & columns; choices; choices &= choices - 1) {
        int bit = choices & -choices;
        if (perfect(remaining ^ (1 << i), columns ^ bit, rows)) return true;
    }
    return false;
}

int support(int remaining, int columns, const Rows& rows, int rootmask,
            const std::array<int,512>& heights, std::array<int,4>& pairs, int q) {
    if (!remaining) {
        int value = 0;
        for (int bits=0; bits < (1<<q); ++bits) {
            int mask = rootmask;
            for (int i=0; i<q; ++i) if (bits & (1<<i)) mask |= pairs[i];
            int sign = (q - __builtin_popcount(bits)) % 2 ? -1 : 1;
            value += sign*heights[mask];
        }
        return value;
    }
    int i=__builtin_ctz(remaining), best=std::numeric_limits<int>::max();
    for (int next=rows[i]&columns; next; next &= next-1) {
        int bit = next & -next;
        pairs[q] = bit | (1 << i);
        best=std::min(best,support(remaining ^ (1 << i), columns ^ bit, rows,
                                   rootmask, heights, pairs, q+1));
    }
    return best;
}

int main(int argc, char** argv) {
    if (argc != 2) return 1;
    int n = std::stoi(argv[1]);
    if (n < 3 || n > 9 || n % 2 == 0) return 1;
    const int full = (1 << n) - 1;
    int classes = 0, minpaths = std::numeric_limits<int>::max(), mincycles = minpaths;
    int minsupport = minpaths;
    std::string word;
    while (std::cin >> word) {
        if (int(word.size()) != n*(n-1)/2) return 2;
        Rows rows{};
        int pos = 0;
        for (int i=0; i<n; ++i) for (int j=i+1; j<n; ++j) {
            if (word[pos++] == '1') rows[i] |= 1 << j;
            else rows[j] |= 1 << i;
        }
        bool fits = false;
        for (int v=0; v<n && !fits; ++v) {
            int right = rows[v];
            if (2*__builtin_popcount(right) != n-1) continue;
            fits = perfect(right, full ^ (1 << v) ^ right, rows);
        }
        if (!fits) continue;
        ++classes;
        int values[2]{};
        std::array<int,512> heights{};
        for (int anchored = 0; anchored <= 1; ++anchored) {
            std::array<Rows,512> dp{};
            for (int i=0; i<(anchored ? 1 : n); ++i) dp[1<<i][i]=1;
            for (int used=1; used<full; ++used) for (int ends=used; ends; ends &= ends-1) {
                int i=__builtin_ctz(ends);
                for (int next=rows[i]&~used; next; next &= next-1)
                    dp[used | (next & -next)][__builtin_ctz(next)] += dp[used][i];
            }
            if (!anchored) for (int used=1; used<=full; ++used)
                for (int i=0; i<n; ++i) heights[used] += dp[used][i];
            for (int i=0; i<n; ++i)
                if (!anchored || (rows[i]&1)) values[anchored]+=dp[full][i];
        }
        for (int v=0; v<n; ++v) {
            if (2*__builtin_popcount(rows[v]) != n-1) continue;
            std::array<int,4> pairs{};
            int cols = full ^ (1 << v) ^ rows[v];
            minsupport=std::min(minsupport,support(rows[v],cols,rows,1<<v,heights,pairs,0));
        }
        minpaths = std::min(minpaths, values[0]);
        mincycles = std::min(mincycles, values[1]);
    }
    std::cout << n << " classes " << classes << " min_paths " << minpaths
              << " min_cycles " << mincycles << " min_support " << minsupport << '\n';
}
