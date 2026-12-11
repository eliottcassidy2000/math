// Exact complete and remaining Collatz derivative collisions for (x-k)/3^r.
// c++ -O3 -std=c++17 affine_challengers.cpp -o /tmp/affine-challengers
// /tmp/affine-challengers WIDTH r k [--tail | --window EXTRA_BITS]
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <cstdlib>
#include <utility>
#include <vector>

using Count = std::uint64_t;

struct Section {
    std::vector<int> word;
    std::vector<int> tail_class;
    std::vector<int> odd_steps;
    std::vector<std::int64_t> endpoint;
};

Section make_section(int h, int r, int k) {
    const int size = 1 << h;
    std::int64_t denominator = 1;
    for (int i = 0; i < r; ++i) denominator *= 3;
    std::map<std::pair<int, std::int64_t>, int> classes;
    Section section{std::vector<int>(size), std::vector<int>(size),
                    std::vector<int>(size), std::vector<std::int64_t>(size)};
    for (int x = 0; x < size; ++x) {
        std::int64_t numerator = x-k;
        int word = 0;
        int odd_steps = 0;
        for (int j = 0; j < h; ++j) {
            if (numerator % 2) {
                word |= 1 << j;
                ++odd_steps;
                numerator = 3*numerator + denominator;
            }
            numerator /= 2;
        }
        section.word[x] = word;
        section.odd_steps[x] = odd_steps;
        section.endpoint[x] = numerator;
        const auto tag = std::make_pair(odd_steps, numerator);
        section.tail_class[x] = classes.emplace(tag, classes.size()).first->second;
    }
    return section;
}

// Counts the stable numerator C + L/2^n for all cells of the fixed square.
// The cutoff is computed from every endpoint comparison, including failures.
void fixed_square(const Section& section, int h, int extra) {
    const int size = 1 << h;
    std::vector<unsigned> closed(size/2), lift(size/2);
    Count constant = 0, linear = 0, quadratic = 0;
    int cutoff = 0;
    for (int d = 1; d < size; ++d) {
        const int bit = d & -d;
        const int shift = 1 + __builtin_ctz(static_cast<unsigned>(d));
        const int bins = size >> shift;
        std::fill_n(closed.begin(), bins, 0);
        std::fill_n(lift.begin(), bins, 0);
        for (int start = 0; start < size; start += 2*bit) {
            for (int x = start; x < start+bit; ++x) {
                const int y = x ^ d;
                const int out = (section.word[x] ^ section.word[y]) >> shift;
                const auto delta = section.endpoint[x]-section.endpoint[y];
                const auto gap = unsigned(std::abs(section.odd_steps[x]-section.odd_steps[y]));
                if (extra >= 0) {
                    const int v = gap == 0 ? extra : (gap % 2 ? 1 : 2 + __builtin_ctz(gap));
                    const int divisor = 1 << std::min(v, extra);
                    if (delta % divisor == 0) lift[out] += divisor;
                } else if (!gap && !delta) {
                    ++closed[out];
                } else if (!gap) {
                    cutoff = std::max(cutoff,1+__builtin_ctzll(Count(delta)));
                } else {
                    const int v = (gap % 2) ? 1 : 2 + __builtin_ctz(gap);
                    cutoff = std::max(cutoff,v);
                    const int divisor = 1 << v;
                    if (delta % divisor == 0) lift[out] += divisor;
                }
            }
        }
        for (int i=0; i<bins; ++i) {
            const Count c = 2*closed[i], l = 2*lift[i];
            constant += c*c;
            linear += 2*c*l;
            quadratic += l*l;
        }
    }
    if (extra >= 0) std::cout << quadratic << '\n';
    else std::cout << cutoff << ' ' << constant << ' ' << linear << ' ' << quadratic << '\n';
}

int main(int argc, char** argv) {
    try {
        const bool tail = argc == 5 && std::string(argv[4]) == "--tail";
        const bool window = argc == 6 && std::string(argv[4]) == "--window";
        if (argc != 4 && !tail && !window) throw std::invalid_argument("usage: affine-challengers WIDTH r k [--tail | --window EXTRA_BITS]");
        const int h = std::stoi(argv[1]), r = std::stoi(argv[2]);
        if (h < 1 || h > 18 || r < 0 || r > 12)
            throw std::invalid_argument("supported widths 1..18 and denominator exponents 0..12");
        const int n = 1 << h;
        const int k = int((std::stoll(argv[3]) % n + n) % n);
        const Section section = make_section(h, r, k);
        if (tail || window) {
            if (h > 16) throw std::invalid_argument("fixed-square mode supports width up to 16");
            int extra = -1;
            if (window) {
                extra = std::stoi(argv[5]);
                if (extra < 0 || extra > (63-3*h)/2 || extra+h > 31)
                    throw std::invalid_argument("window exceeds exact counter range");
            }
            fixed_square(section,h,extra);
            return 0;
        }
        std::vector<unsigned> closed(n/2), all(n/2);
        Count closed_twice = 0, mixed = 0, remaining_twice = 0;
        for (int d = 1; d < n; ++d) {
            const int bit = d & -d;
            const int shift = 1 + __builtin_ctz(static_cast<unsigned>(d));
            const int bins = n >> shift;
            std::fill_n(closed.begin(), bins, 0);
            std::fill_n(all.begin(), bins, 0);
            for (int start = 0; start < n; start += 2*bit) {
                for (int x = start; x < start+bit; ++x) {
                    const int y = x ^ d;
                    const int out = (section.word[x] ^ section.word[y]) >> shift;
                    ++all[out];
                    closed[out] += section.tail_class[x] == section.tail_class[y];
                }
            }
            for (int i = 0; i < bins; ++i) {
                const Count c = 2*closed[i];
                const Count u = 2*(all[i]-closed[i]);
                closed_twice += c*c;
                mixed += 2*c*u;
                remaining_twice += u*u;
            }
        }
        const Count total = Count(n)*n + closed_twice + mixed + remaining_twice;
        std::cout << h << ' ' << r << ' ' << k << ' ' << closed_twice << ' '
                  << mixed << ' ' << remaining_twice << ' ' << total << '\n';
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
