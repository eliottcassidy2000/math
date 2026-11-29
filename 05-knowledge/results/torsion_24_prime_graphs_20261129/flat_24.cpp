// Exact midpoint inverse for the six-site 23/25 pair. See NINES.md.
// c++ -std=c++17 -O3 flat_24.cpp -o /tmp/flat-24
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>

using Wide = __int128_t;
using Half = std::uint64_t;

struct Byte {
    int reversed, loss;
};
std::array<Byte, 256> chunks;

void prepare() {
    for (int b = 0; b < 256; ++b) {
        int h = 0, u = 0, e = 0;
        for (int j = 0; j < 8; ++j) {
            const int bit = (b >> j) & 1;
            h += bit * (u - e);
            u = 2 * u - bit;
            e = bit;
        }
        chunks[b] = {-u, -h};
    }
}

Wide midpoint(Wide x) {
    Wide h = 24, u = 50;
    int e = 2;
    while (x) {
        const int b = int(x & 255);
        h += b * u - (b & 1) * e - 9 * chunks[b].loss;
        x >>= 8;
        if (x) {
            u = (u << 8) - 9 * chunks[b].reversed;
            e = 9 * (b >> 7);
        }
    }
    return h;
}

Half reverse(Half z, int width) {
    Half y = 0;
    for (int j = 0; j < width; j += 8) {
        y = (y << 8) | chunks[z & 255].reversed;
        z >>= 8;
    }
    return y >> ((8 - width % 8) % 8);
}

struct Search {
    int p, k;
    Half s, first, last;
    Wide target;
    Half tested = 0, candidates = 0, hits = 0;

    explicit Search(int exponent): p(exponent), k(p - 3), s(Half(1) << k) {
        target = (Wide(1) << (p - 1)) * ((Wide(1) << p) - 1);
        const Wide low = (target - 24 + 49) / 50;
        const Wide high = (target - 24 + 2) / 41;
        assert(low >= Wide(s) * s / 2 && high < Wide(s) * s);
        first = Half(low / s);
        last = Half(high / s);
    }

    void inspect(Half v) {
        if (v < first || v > last) return;
        ++tested;
        const Wide d = target - 24, us = Wide(50) * s;
        // Safe outward rounding of the reciprocal-address bounds in NINES.md.
        Wide lo = (us - (d + 2) / v) / 9 - 3;
        Wide hi = (us - d / (v + 1)) / 9 + 3 + (3 * k) / (4 * v);
        lo = std::max(Wide(0), lo);
        hi = std::min(Wide(s - 1), hi);
        for (Wide z = lo; z <= hi; ++z) {
            const Half y = reverse(Half(z), k);
            const Wide x = Wide(s) * v + y;
            const int residue = int(x % 18);
            if (residue != 3 && residue != 8) continue;
            ++candidates;
            if (midpoint(x) == target) {
                ++hits;
                std::cout << "exact address halves " << v << " " << y << "\n";
            }
        }
    }

    void print() const {
        std::cout << "p=" << p << " admissible high halves tested=" << tested
                  << " addresses evaluated=" << candidates << " exact=" << hits << "\n";
    }
};

int main(int argc, char** argv) {
    prepare();
    for (Half x = 0; x < 1024; ++x) {
        Wide h = 24, e = 2, u = 50;
        for (Half t = x; t; t >>= 1) {
            if (t & 1) {h += u - e; e = 9; u = 2 * u - 9;}
            else {e = 0; u *= 2;}
        }
        assert(midpoint(x) == h);
    }
    for (int p : {5, 7, 13, 17, 19, 31}) {
        Search search(p);
        for (Half v = search.first; v <= search.last; ++v) search.inspect(v);
        if (p <= 13) {
            int direct = 0;
            for (Half x = search.s * search.s / 2; x < search.s * search.s; ++x)
                direct += midpoint(x) == search.target;
            assert(search.hits == Half(direct));
        }
        search.print();
    }
    const int limit = argc > 1 ? std::atoi(argv[1]) : 8192;
    if (limit < 2 || limit > 32768) return 2;
    Search search(61);
    for (int b = 2; b <= limit; ++b) {
        const int start = std::max((b + 1) / 2, int((Wide(search.first) * b + search.s - 1) / search.s));
        const int end = std::min(b - 1, int(((Wide(search.last + 1) * b - 1) / search.s)));
        for (int a = start; a <= end; ++a) {
            if (std::gcd(a, b) == 1) search.inspect(Half(Wide(search.s) * a / b));
        }
    }
    search.print();
}
