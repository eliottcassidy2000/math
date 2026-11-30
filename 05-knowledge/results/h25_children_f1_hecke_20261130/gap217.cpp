// All low-height strong cores on orders 8--10 come from nauty's census
// through order 9 and the strong one-vertex deletion theorem.
#include <algorithm>
#include <array>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>

using Rows = std::array<int,12>;

int height(const Rows &rows, int n) {
    static int dp[1 << 12][12];
    int full = (1 << n)-1;
    for (int mask = 1; mask <= full; ++mask) {
        for (int bits = mask; bits; bits &= bits-1) {
            int i = __builtin_ctz(bits);
            int rest = mask ^ (1 << i);
            int count = 0;
            for (int out = rest & rows[i]; out; out &= out-1)
                count += dp[rest][__builtin_ctz(out)];
            dp[mask][i] = rest ? count : 1;
        }
    }
    int total = 0;
    for (int i = 0; i < n; ++i) total += dp[full][i];
    return total;
}

Rows extend(Rows old, int n, int out) {
    old[n] = out;
    for (int i = 0; i < n; ++i)
        if (!(out & (1<<i))) old[i] |= 1<<n;
    return old;
}

Rows flip(Rows rows, int i, int j) {
    rows[i] ^= 1 << j;
    rows[j] ^= 1 << i;
    return rows;
}

void inspect(const Rows &rows, int n, std::set<int> &finite_hits) {
    auto consider = [&](int h) {
        int delta = h-217;
        if (delta < 476 || delta % 238) return;
        int q = delta/238;
        if (!(q & (q-1))) finite_hits.insert(q);
    };
    for (int r = 0; r <= n; ++r) {
        // r=n is a fresh source, with bidirectional connections after relaxation.
        Rows relaxed = rows;
        if (r==n) relaxed[r] = (1<<n)-1;
        for (int i = 0; i < n; ++i)
            if (i!=r) relaxed[i] |= 1<<r;
        int response = height(relaxed,n+(r==n));
        if (response/(response & -response)==119)
            throw std::runtime_error("positive-gap companion exists");
    }
    Rows sink = extend(rows,n,0);
    Rows source = extend(rows,n,(1<<n)-1);
    for (int i = 0; i < n; ++i) {
        consider(height(flip(sink,i,n),n+1));
        consider(height(flip(source,i,n),n+1));
        for (int j = 0; j < i; ++j) consider(height(flip(rows,i,j),n));
    }
    consider(height(flip(extend(source,n+1,0),n,n+1),n+2));
}

int main(int argc, char **argv) {
    if (argc != 2) return 1;
    int n = std::stoi(argv[1]);
    int classes = 0, direct = 0, low = 0, inserted = 0;
    std::set<int> finite_hits;
    std::string word;
    while (std::cin >> word) {
        ++classes;
        Rows rows{};
        int k = 0;
        for (int i = 0; i < n; ++i) {
            for (int j = i+1; j < n; ++j) {
                if (word.at(k++)=='1') rows[i] |= 1<<j;
                else rows[j] |= 1<<i;
            }
        }
        int h = height(rows,n);
        if (h==217) { ++direct; inspect(rows,n,finite_hits); }
        if (n!=9 || h>217) continue;
        ++low;
        for (int out = 1; out < (1<<n)-1; ++out) {
            Rows bigger = extend(rows,n,out);
            if (height(bigger,n+1)!=217) continue;
            ++inserted;
            inspect(bigger,n+1,finite_hits);
        }
    }
    if ((n==8 && (classes!=6008 || direct!=22)) ||
        (n==9 && (classes!=178133 || direct!=19 || low!=726 || inserted!=22)) ||
        (n<8 && direct!=0)) throw std::runtime_error("strong-core census");
    std::set<int> expected = n==9 ? std::set<int>{2} : std::set<int>{};
    if (finite_hits != expected) throw std::runtime_error("finite one-flip hits");
    std::cout << "order " << n << ", classes " << classes << ", exact " << direct
              << ", successful insertions " << inserted << ", finite 2^k hits";
    for (int power : finite_hits) std::cout << ' ' << power;
    std::cout << '\n';
}
