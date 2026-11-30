// Compute the eventual additive offset for each supplied order of marked quotient.
#define main wide_census_original_main
#include "../artin_zeckendorf_aliquot_level11_20261130/GATE_WIDE.cpp"
#undef main
#include <limits>

bool binary_rate(const std::vector<Row>& incoming, int mark) {
    // A nonempty bipartite graph has matching number one iff its edges share a vertex.
    Row common = ~Row(0);
    bool found = false;
    for (int u = 0; u < int(incoming.size()); ++u) {
        if (!(incoming[mark] & (1u << u))) continue;
        for (Row bits = incoming[u] & ~(incoming[mark] | (1u << mark)); bits; bits &= bits-1) {
            const int v = __builtin_ctz(bits);
            common &= (1u << u) | (1u << v);
            if (!common) return false;
            found = true;
        }
    }
    return found;
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    const int n = std::atoi(argv[1]);
    if (n < 3 || n > 11) return 2;
    std::string bits;
    std::int64_t best = std::numeric_limits<std::int64_t>::max();
    std::uint64_t total = 0, eligible = 0, best_slope = 0;
    while (std::cin >> bits) {
        if (bits.size() != n*(n-1)/2) return 2;
        std::vector<Row> incoming(n,0);
        int index = 0;
        for (int i=0; i<n; ++i) for (int j=i+1; j<n; ++j) {
            const char bit = bits[index++];
            if (bit == '1') incoming[j] |= 1u << i;
            else if (bit == '0') incoming[i] |= 1u << j;
            else return 2;
        }
        ++total;
        Count first = 0;
        for (int v=0; v<n; ++v) {
            if (!binary_rate(incoming,v)) continue;
            if (!first) first = paths(incoming);
            const Count second = paths(duplicate(incoming,v));
            const Count slope = (second-first)/2;
            if (!slope || (slope & (slope-1))) continue;
            ++eligible;
            const auto intercept = std::int64_t(first)-2*std::int64_t(slope);
            if (intercept < best) {
                best = intercept;
                best_slope = slope;
            }
        }
    }
    std::cout << "exterior " << n-1 << " classes " << total << " dyadic marks "
              << eligible << " minimum intercept " << best << " at slope " << best_slope << '\n';
}
