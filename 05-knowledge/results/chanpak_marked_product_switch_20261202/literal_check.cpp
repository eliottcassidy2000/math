// Independently count ordered Hamiltonian paths in each tournament supplied on one line.
#include <cstdint>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

std::uint64_t count_paths(const std::vector<unsigned>& outgoing) {
    const unsigned n = outgoing.size();
    if (n < 1 || n > 20) throw std::invalid_argument("expected 1..20 outgoing rows");
    const unsigned limit = 1u << n;
    std::vector<unsigned> incoming(n);
    for (unsigned i = 0; i < n; ++i) {
        if (outgoing[i] >= limit || ((outgoing[i] >> i) & 1u))
            throw std::invalid_argument("invalid row");
        for (unsigned j = i + 1; j < n; ++j) {
            bool forward = (outgoing[i] >> j) & 1u;
            bool backward = (outgoing[j] >> i) & 1u;
            if (forward == backward) throw std::invalid_argument("invalid pair");
            if (forward) incoming[j] |= 1u << i;
            else incoming[i] |= 1u << j;
        }
    }
    // No subset has more than 20! paths, so unsigned 64-bit arithmetic is exact.
    std::vector<std::uint64_t> ends(static_cast<std::size_t>(n) * limit);
    for (unsigned mask = 1; mask < limit; ++mask) {
        for (unsigned remaining = mask; remaining; remaining &= remaining - 1) {
            unsigned end = __builtin_ctz(remaining);
            unsigned old = mask ^ (1u << end);
            std::uint64_t count = old == 0;
            for (unsigned choices = incoming[end] & old; choices; choices &= choices - 1)
                count += ends[n * old + __builtin_ctz(choices)];
            ends[n * mask + end] = count;
        }
    }
    std::uint64_t total = 0;
    for (unsigned end = 0; end < n; ++end) total += ends[n * (limit - 1) + end];
    return total;
}

int main() {
    for (std::string line; std::getline(std::cin, line); ) {
        std::istringstream input(line);
        std::vector<unsigned> rows;
        for (unsigned row; input >> row; ) rows.push_back(row);
        std::cout << count_paths(rows) << '\n';
    }
}
