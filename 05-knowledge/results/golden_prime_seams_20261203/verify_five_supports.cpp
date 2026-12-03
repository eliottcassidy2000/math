// c++ -std=c++17 -O2 verify_five_supports.cpp -o /tmp/five-supports
// gentourng -q 9 | /tmp/five-supports 9
#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Rows = std::array<int, 10>;

bool has_five_cycle(const Rows& out, int n, int mask) {
    const int rest = ((1 << n) - 1) ^ mask;
    for (int s = rest; s; s &= s-1) {
        int neighbors = out[__builtin_ctz(s)] & mask;
        if (neighbors && neighbors != mask) return false;
    }
    for (int s = mask; s; s &= s-1) {
        if (__builtin_popcount(out[__builtin_ctz(s)] & mask) != 2) return false;
    }
    // Certify the literal permutation on the regular five vertices.
    std::vector<int> cycle;
    for (int i = 0; i < n; ++i)
        if (mask & (1 << i)) cycle.push_back(i);
    do {
        bool automorphism = true;
        for (int i = 0; i < 5; ++i)
            for (int j = 0; j < i; ++j)
                if (((out[cycle[i]] >> cycle[j]) & 1) !=
                    ((out[cycle[(i+1)%5]] >> cycle[(j+1)%5]) & 1))
                    automorphism = false;
        if (automorphism) return true;
    } while (std::next_permutation(cycle.begin()+1, cycle.end()));
    throw std::logic_error("regular five-module has no cyclic automorphism");
}

bool self_converse(const Rows& out, int n) {
    std::vector<int> p(n);
    std::iota(p.begin(), p.end(), 0);
    do {
        bool isomorphism = true;
        for (int i = 0; i < n && isomorphism; ++i) {
            if (__builtin_popcount(out[i]) + __builtin_popcount(out[p[i]]) != n-1) {
                isomorphism = false;
                break;
            }
            for (int j = 0; j < i; ++j) {
                if (((out[i] >> j) & 1) == ((out[p[i]] >> p[j]) & 1)) {
                    isomorphism = false;
                    break;
                }
            }
        }
        if (isomorphism) return true;
    } while (std::next_permutation(p.begin(), p.end()));
    return false;
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    int n = std::stoi(argv[1]);
    if (n < 7 || n > 9) return 2;
    std::vector<int> masks;
    for (int mask=0; mask < 1 << n; ++mask)
        if (__builtin_popcount(mask)==5) masks.push_back(mask);
    int total = 0, hits = 0, multiple = 0, opposite = 0;
    for (std::string upper; std::getline(std::cin, upper);) {
        if (upper.size() != static_cast<unsigned>(n*(n-1)/2))
            throw std::runtime_error("expected gentourng ASCII upper triangle");
        Rows out{};
        int pos = 0;
        for (int i = 0; i < n; ++i) for (int j = i+1; j < n; ++j) {
            char bit = upper[pos++];
            if (bit == '1') out[i] |= 1 << j;
            else if (bit == '0') out[j] |= 1 << i;
            else throw std::runtime_error("invalid arc");
        }
        int marked = 0;
        for (int mask : masks) marked += has_five_cycle(out, n, mask);
        ++total;
        if (marked) {
            ++hits;
            multiple += marked > 1;
            opposite += self_converse(out, n);
        }
    }
    std::cout << "n=" << n << " classes=" << total << " hits=" << hits
              << " multiple_supports=" << multiple << " self_converse=" << opposite << '\n';
    if (total != std::array<int,3>{456,6880,191536}[n-7] ||
        hits != std::array<int,3>{4,12,48}[n-7] ||
        opposite != std::array<int,3>{2,0,8}[n-7] || multiple != 0) return 1;
}
