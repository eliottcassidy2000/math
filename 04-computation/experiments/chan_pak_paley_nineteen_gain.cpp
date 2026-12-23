// Certificates on ordinary Paley tournaments. Compile with -O3 -std=c++17.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <vector>

using Mask = unsigned;
using Count = std::uint64_t;
using Board = std::vector<Mask>;
using Deck = std::map<Mask, unsigned>;

Board paley(int p) {
    Board a(p);
    for (int i = 0; i < p; ++i)
        for (int j = 1; j < p; ++j) a[i] |= 1u << ((i+j*j)%p);
    for (int i = 0; i < p; ++i)
        for (int j = 0; j < i; ++j)
            assert(((a[i]>>j)&1u) != ((a[j]>>i)&1u));
    return a;
}

Board add(const Board& a, Mask wins) {
    Board b(a);
    int p = a.size();
    for (int i = 0; i < p; ++i)
        if (!((wins>>i)&1u)) b[i] |= 3u<<p;
    b.push_back(wins | (2u<<p));
    b.push_back(wins);
    return b;
}

Count plus_checked(Count x, Count y) {
    assert(x <= std::numeric_limits<Count>::max()-y);
    return x+y;
}

Count paths(const Board& a) {
    // Index the column ending at i by deleting bit i of the subset.
    int n = a.size();
    assert(n <= 21);
    const Mask end = 1u<<n;
    std::vector<Count> dp((end/2)*n);
    auto index = [n](Mask s, int i) {
        return n*((s&((1u<<i)-1)) | ((s>>(i+1))<<i))+i;
    };
    for (Mask s = 1; s < end; ++s)
        for (Mask z = s; z; z &= z-1) {
            int i = __builtin_ctz(z);
            Mask r = s^(1u<<i);
            Count v = !r;
            for (Mask t = r&~a[i]; t; t &= t-1)
                v = plus_checked(v,dp[index(r,__builtin_ctz(t))]);
            dp[index(s,i)] = v;
        }
    return std::accumulate(dp.end()-n,dp.end(),Count(0),plus_checked);
}

Deck deck(int p, Mask mask, int level) {
    Deck out;
    for (Mask s = mask; s; s = (s-1)&mask) {
        if (__builtin_popcount(s) != level) continue;
        Mask best = s;
        for (int t = 1; t < p; ++t)
            for (int b = 0; b < p; ++b) {
                Mask y = 0;
                for (Mask z = s; z; z &= z-1)
                    y |= 1u << ((t*t*__builtin_ctz(z)+b)%p);
                best = std::min(best,y);
            }
        ++out[best];
    }
    return out;
}

int main() {
    for (auto p : {7,11,19}) {
        Count h = paths(paley(p));
        std::cout << p << " ordinary " << h << std::endl;
        assert(h == (p == 7 ? 189ULL : p == 11 ? 95095ULL : 1172695746915ULL));
    }
    Board a = paley(19);
    auto test = [&](Mask x, Mask y, Count lo, Count hi) {
        for (int k = 1; k <= 3; ++k) assert(deck(19,x,k) == deck(19,y,k));
        assert(deck(19,x,4) != deck(19,y,4));
        Count h = paths(add(a,x)), g = paths(add(a,y));
        assert(h == lo && g == hi && h > g);
        std::cout << x << " -> " << y << "  " << h << " -> " << g << std::endl;
        return h-g;
    };
    Count u = test(55,131111,64960996659749ULL,64960978696385ULL);
    Count v = test(65575,8455,64961264056285ULL,64961225470805ULL);
    assert(std::gcd(u,v) == 4 && std::gcd(v,Count(6)) == 2);
    assert((64961264056285ULL%3) && (64961225470805ULL%3));
}
