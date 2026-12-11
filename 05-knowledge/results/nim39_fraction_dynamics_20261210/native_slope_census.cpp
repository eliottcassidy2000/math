// Exact finite contributions from coalesced Collatz parity words.
// Build: c++ -O3 -std=c++17 native_slope_census.cpp -o /tmp/native-slope
// Run: /tmp/native-slope 17 22
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Integer = std::uint64_t;

struct Address {
    Integer section;
    unsigned raw;
    unsigned word;
};

struct Group {
    unsigned first;
    unsigned stop;
};

std::vector<Address> grouped_addresses(int width) {
    const unsigned n = 1u << width;
    std::vector<Address> addresses;
    addresses.reserve(n);
    for (unsigned a = 0; a < n; ++a) {
        Integer x = a;
        unsigned word = 0, weight = 0;
        for (int step = 0; step < width; ++step) {
            if (x & 1) {
                word |= 1u << step;
                ++weight;
                x = 3*x + 1;
            }
            x >>= 1;
        }
        addresses.push_back({(x << 6) | weight, a, word});
    }
    std::sort(addresses.begin(), addresses.end(), [](const Address& a, const Address& b) {
        return a.section < b.section;
    });
    return addresses;
}

void certificate(int width) {
    const Integer n = Integer(1) << width;
    const auto addresses = grouped_addresses(width);
    std::vector<Group> groups;
    Integer pairs = 0;
    for (unsigned first = 0; first < n;) {
        unsigned stop = first + 1;
        while (stop < n && addresses[first].section == addresses[stop].section) ++stop;
        if (stop - first > 1) {
            groups.push_back({first, stop});
            pairs += Integer(stop-first)*(stop-first-1)/2;
        }
        first = stop;
    }

    // Process raw XOR residue classes independently to limit peak memory.
    const unsigned parts = 1u << std::max(0, width-18);
    Integer total = 3*n*n, odd = n*n, accounted = 0;
    std::vector<Integer> keys;
    for (unsigned residue = 0; residue < parts; ++residue) {
        keys.clear();
        for (const Group& group : groups) {
            for (unsigned i = group.first; i < group.stop; ++i) {
                const auto& a = addresses[i];
                for (unsigned j = i+1; j < group.stop; ++j) {
                    const auto& b = addresses[j];
                    const Integer d = a.raw ^ b.raw;
                    if ((d & (parts-1)) != residue) continue;
                    const unsigned s = a.word ^ b.word;
                    keys.push_back((((d << width) | s) << 1) | (a.raw & 1));
                }
            }
        }
        accounted += keys.size();
        std::sort(keys.begin(), keys.end());
        for (std::size_t first = 0; first < keys.size();) {
            const Integer cell = keys[first] >> 1;
            std::size_t split = first, stop;
            while (split < keys.size() && keys[split] == 2*cell) ++split;
            stop = split;
            while (stop < keys.size() && keys[stop] == 2*cell+1) ++stop;
            const Integer ordered = 2*(stop-first);
            const Integer square = ordered*ordered;
            total += 3*square;
            if ((cell >> width) & 1) odd += 2*square;
            else odd += 16*Integer(split-first)*(stop-split);
            first = stop;
        }
    }
    if (accounted != pairs) throw std::logic_error("incomplete pair partition");
    std::cout << "width " << width << " pairs " << pairs << " total " << total
              << " odd " << odd << " denominator " << n*n << std::endl;
}

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    int low, high;
    try {
        low = std::stoi(argv[1]);
        high = std::stoi(argv[2]);
    } catch (const std::exception&) { return 2; }
    if (low < 1 || high < low || high > 24) return 2;
    for (int width = low; width <= high; ++width) certificate(width);
}
