// c++ -O3 -std=c++17 HISTORIES-paley.cpp -o /tmp/paley-contact && /tmp/paley-contact
// Counts paths split by a new vertex with just one outgoing arc to 0.
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using Mask = uint32_t;
using Count = uint64_t;

template<int prime> void contact_polynomial() {
    constexpr int width = prime - 1;
    constexpr Mask states = Mask{1} << width;
    constexpr Mask full = states - 1;
    constexpr Mask half = states >> 1;
    bool square[prime] = {};
    for (int i = 1; i < prime; ++i) square[i * i % prime] = true;
    Mask successors[width] = {};
    Mask root_successors = 0;
    for (int i = 0; i < width; ++i) {
        if (square[i + 1]) root_successors |= Mask{1} << i;
        for (int j = 0; j < width; ++j)
            if (square[(prime + j - i) % prime])
                successors[i] |= Mask{1} << j;
    }
    // The bit for the start vertex is stored implicitly in its own table.
    auto index = [=](Mask subset, int start) -> size_t {
        Mask lower = (Mask{1} << start) - 1;
        Mask compressed = (subset & lower) | ((subset >> 1) & ~lower);
        return size_t(start) * half + compressed;
    };
    std::vector<Count> paths(size_t(width) * half);
    std::vector<Count> totals(states), rooted(states);
    rooted[0] = 1;  // Path consisting only of 0.
    for (Mask subset = 1; subset < states; ++subset) {
        for (Mask options = subset; options; options &= options - 1) {
            int start = __builtin_ctz(options);
            Mask rem = subset ^ (Mask{1} << start);
            Count count = rem == 0;
            for (Mask next = rem & successors[start]; next; next &= next - 1)
                count += paths[index(rem, __builtin_ctz(next))];
            paths[index(subset, start)] = count;
            totals[subset] += count;
            if (root_successors & (Mask{1} << start)) rooted[subset] += count;
        }
    }
    // Start/end contributions at 0 cancel by vertex transitivity.
    __uint128_t gain = 0;
    for (Mask left = 1; left < states; ++left)
        gain += __uint128_t(totals[left]) * rooted[full ^ left];
    assert(gain == Count(gain) && gain % width == 0);
    std::cout << "H(P" << prime << ") = " << rooted[full] * prime
              << "\nH(single contact) - H(base) = " << Count(gain)
              << "\ncoefficient d = " << Count(gain) / width << "\n";
}

int main() {
    contact_polynomial<11>();
    contact_polynomial<23>();
}
