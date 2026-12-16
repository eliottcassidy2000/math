/* Sliding eastern prefix, exact certificate. C++17 with unsigned __int128.
   c++ -std=c++17 -O3 fibcenter_reset.cpp -o /tmp/fibcenter && /tmp/fibcenter */
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <vector>

using State = uint64_t;
using Count = unsigned __int128;
constexpr int cap = 9;
constexpr uint32_t all = 0xffffffffu;

void require(bool ok) {
    if (!ok) throw std::runtime_error("certificate error");
}

// Low 32 bits encode the set of five-bit extensions. The higher word
// encodes the prefix with a sentinel 1 just beyond its last known site.
State advance_state(State state, unsigned center) {
    unsigned prefix = state >> 32;
    int d = 31 - __builtin_clz(prefix);
    unsigned low = prefix ^ (1u << d);
    int length = d+5;
    unsigned mask = (1u << length)-1;
    unsigned next[64], n = 0;
    for (uint32_t table = state & all; table; table &= table-1) {
        unsigned z = low | (__builtin_ctz(table) << d);
        for (unsigned bit : {0u, 1u}) {
            unsigned right = (z >> 1) | (bit << (length-1));
            next[n++] = (((z << 1) | center) ^ (z | right)) & mask;
        }
    }
    require(n > 0);
    unsigned differences = 1u << length;
    for (unsigned i = 0; i < n; ++i) differences |= next[0] ^ next[i];
    int e = std::min(cap, __builtin_ctz(differences));
    unsigned tag = (1u << e) | (next[0] & ((1u << e)-1));
    uint32_t table = 0;
    for (unsigned i = 0; i < n; ++i) table |= 1u << ((next[i] >> e) & 31);
    // Widen by every possible continuation when the prefix has grown.
    for (int j = length-e; j < 5; ++j) table |= table << (1u << j);
    return (State(tag) << 32) | table;
}

void print_decimal(Count x) {
    if (x >= 10) print_decimal(x/10);
    std::cout << char('0'+x%10);
}

int main() {
    State reset = (State(1) << 32) | all;
    for (int i=0; i < 47; ++i) reset = advance_state(reset,1);
    require(advance_state(reset,1) == reset);
    std::vector<State> vertices;
    std::vector<std::array<int, 2>> edges;
    std::unordered_map<State, int> ids;
    auto intern = [&](State s) {
        auto result = ids.emplace(s, vertices.size());
        if (result.second) vertices.push_back(s);
        return result.first->second;
    };
    intern(reset);
    for (size_t i=0; i<vertices.size(); ++i) {
        auto s = vertices[i];
        int white = (s >> 32) > 1 ? intern(advance_state(s,0)) : -1;
        int black = intern(advance_state(s,1));
        edges.push_back({white,black});
    }
    auto n = edges.size();
    require(n == 1011764);
    std::vector<Count> v(n), w(n);
    v[0] = 1;
    constexpr Count fence = Count(1) << 120;
    for (int t=0; t<=135; ++t) {
        for (size_t i=0; i<n; ++i) {
            auto [j,k] = edges[i];
            w[i] = v[k] + (j < 0 ? 0 : v[j]);
            require(w[i] < fence);
            if (t == 135) require(v[i] > 0 && 8*w[i] >= 13*v[i]);
        }
        if (t < 135) v.swap(w);
    }
    std::cout << n << " states, 8 A v >= 13 v, v[0] = ";
    print_decimal(v[0]);
    std::cout << '\n';
}
