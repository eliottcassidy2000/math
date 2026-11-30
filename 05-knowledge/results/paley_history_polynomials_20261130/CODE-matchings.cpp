// c++ -O3 -std=c++17 CODE-matchings.cpp -o /tmp/paley-match && /tmp/paley-match
// At 23 vertices, one table slot per 22-bit subset and compulsory first vertex.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <vector>

using Count = std::uint64_t;
using Mask = std::uint32_t;
using Edge = std::pair<int, int>;

static Count path_count(int p, const std::vector<Edge>& flips) {
    Mask full = (Mask{1} << p) - 1;
    Mask half = Mask{1} << (p - 1);
    std::vector<Mask> successors(p);
    for (int i = 0; i < p; ++i)
        for (int j = 1; j < p; ++j)
            successors[i] |= Mask{1} << ((i + j * j) % p);
    for (auto [a, b] : flips) {
        successors[a] ^= Mask{1} << b;
        successors[b] ^= Mask{1} << a;
    }
    std::vector<Count> table(size_t(p) * half);
    auto index = [=](Mask set, int v) {
        Mask lower = (Mask{1} << v) - 1;
        return size_t(v) * half + ((set & lower) | ((set >> 1) & ~lower));
    };
    Count largest = 0;
    for (Mask set = 1; set <= full; ++set) {
        for (Mask possible = set; possible; possible &= possible - 1) {
            int start = __builtin_ctz(possible);
            Mask rest = set ^ (Mask{1} << start);
            Count h = rest == 0;
            for (Mask next = rest & successors[start]; next; next &= next - 1)
                h += table[index(rest, __builtin_ctz(next))];
            table[index(set, start)] = h;
            if (h > largest) largest = h;
        }
    }
    // Induction: every addition accumulated at most p entries below this bound.
    assert(largest < std::numeric_limits<Count>::max() / p);
    Count total = 0;
    for (int start = 0; start < p; ++start) total += table[index(full, start)];
    return total;
}

static void match(int p, int used_mask, std::vector<Edge>& flips) {
    if (!used_mask) {
        std::cout << p;
        for (auto [a, b] : flips) std::cout << " (" << a << "," << b << ")";
        std::cout << " " << path_count(p, flips) << std::endl;
        return;
    }
    int first = __builtin_ctz(used_mask);
    int rest = used_mask ^ (1 << first);
    for (int options = rest; options; options &= options - 1) {
        int other = __builtin_ctz(options);
        flips.emplace_back(first, other);
        match(p, rest ^ (1 << other), flips);
        flips.pop_back();
    }
}

int main() {
    std::vector<Edge> flips;
    match(11, (1 << 4) - 1, flips);
    match(23, (1 << 6) - 1, flips);
}
