// c++ -O3 -std=c++17 CODE-count.cpp -o /tmp/paley-descents && /tmp/paley-descents
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <vector>

using Count = std::uint64_t;
using Mask = std::uint32_t;

static Count checked(__uint128_t x) {
    assert(x <= std::numeric_limits<Count>::max());
    return static_cast<Count>(x);
}

// Record Hamilton orderings ending at 0 with zero or one backwards step.
// Translation moves the penultimate vertex to 0 after the last step is cut.
static void count(int p) {
    const Mask states = Mask{1} << (p - 1);
    const Mask full = (states << 1) - 1;
    Mask predecessor = 0;
    for (int i = 1; i < p; ++i) predecessor |= Mask{1} << (p - i * i % p);
    std::vector<std::array<Count, 2>> paths(states);
    paths[0] = {1, 0};
    for (int size = 1; size < p; ++size) {
        for (Mask state = 1; state < states; ++state) {
            if (__builtin_popcount(state) != size) continue;
            Mask rest = state << 1;
            __uint128_t zero = 0, one = 0;
            for (Mask choices = rest; choices; choices &= choices - 1) {
                int i = __builtin_ctz(choices);
                Mask shifted = ((rest >> i) | ((rest << (p - i)) & full)) >> 1;
                auto prev = paths[shifted];
                if ((predecessor >> i) & 1) {
                    zero += prev[0];
                    one += prev[1];
                } else {
                    one += prev[0];
                }
            }
            paths[state] = {checked(zero), checked(one)};
        }
    }
    Count h0 = checked(__uint128_t(p) * paths.back()[0]);
    Count h1 = checked(__uint128_t(p) * paths.back()[1]);
    Count losses = checked(__uint128_t(p - 1) * h0);
    int arcs = p * (p - 1) / 2;
    assert(h1 % arcs == 0 && losses % arcs == 0);
    std::cout << p << " H0=" << h0 << " H1=" << h1
              << " Hflip=" << h0 - losses / arcs + h1 / arcs << '\n';
}

int main() {
    for (int p : {7, 11, 23}) count(p);
}
