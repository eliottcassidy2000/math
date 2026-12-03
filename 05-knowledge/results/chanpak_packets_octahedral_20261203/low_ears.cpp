// Emit all strong one-site extensions of strong parents with height at most 249.
// Use the endpoint subset recursions shared with the direct rooted-profile test.
#define DONOR_PROFILES_LIBRARY
#include "donor_profiles.cpp"
#include <string>

int main() {
    constexpr int cap = 249;
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    int n;
    std::uint64_t code;
    while (std::cin >> n >> code) {
        if (n < 3 || n > 10) return 2;
        const int full = (1 << n) - 1;
        Rows out{}, in{};
        int bit = 0;
        for (int u = 0; u < n; ++u) for (int v = u + 1; v < n; ++v) {
            int a = u, b = v;
            if ((code >> bit++) & 1) std::swap(a, b);
            out[a] |= 1 << b;
            in[b] |= 1 << a;
        }
        accumulate(n, in, ends, true);
        accumulate(n, out, starts, false);
        Count joins[10][10]{};
        for (int subset = 1; subset < full; ++subset) {
            const int complement = full ^ subset;
            for (int us = subset; us; us &= us - 1) {
                int u = __builtin_ctz(static_cast<unsigned>(us));
                for (int vs = complement; vs; vs &= vs - 1) {
                    int v = __builtin_ctz(static_cast<unsigned>(vs));
                    joins[u][v] += ends[subset][u] * starts[complement][v];
                }
            }
        }
        // A new vertex with contacts in both directions to a strong parent
        // gives a strong child. Locate the new vertex along its Hamilton path.
        for (int incoming = 1; incoming < full; ++incoming) {
            const int outgoing = full ^ incoming;
            Count h = 0;
            for (int vs = outgoing; vs; vs &= vs - 1)
                h += starts[full][__builtin_ctz(static_cast<unsigned>(vs))];
            for (int us = incoming; us; us &= us - 1) {
                int u = __builtin_ctz(static_cast<unsigned>(us));
                h += ends[full][u];
                for (int vs = outgoing; vs; vs &= vs - 1)
                    h += joins[u][__builtin_ctz(static_cast<unsigned>(vs))];
                if (h > cap) break;
            }
            if (h > cap) continue;
            // digraph6 packs the row-by-row adjacency, most significant bit first.
            const int order = n + 1;
            std::string word(2 + (order * order + 5) / 6, '?');
            word[0] = '&';
            word[1] = static_cast<char>(63 + order);
            for (int u = 0; u < order; ++u) {
                int row = u == n ? outgoing : out[u] | (((incoming >> u) & 1) << n);
                for (int vs = row; vs; vs &= vs - 1) {
                    int k = u * order + __builtin_ctz(static_cast<unsigned>(vs));
                    word[2 + k/6] += 1 << (5 - k%6);
                }
            }
            std::cout << word << '\n';
        }
    }
}
