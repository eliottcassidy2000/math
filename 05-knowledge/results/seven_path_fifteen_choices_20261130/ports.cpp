// Emit path and cycle coefficients for fixed unique entry and exit sites.
// Compile with c++ -std=c++17 -O3 ports.cpp -o /tmp/seven-ports
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>

using Row = unsigned;
using Count = std::uint64_t;
using Graph = std::vector<Row>;

static bool beats(const Graph& rows, int i, int j) {
    return (rows[i] >> j) & 1U;
}

static Graph core_rows(int order, unsigned mask) {
    Graph rows(order);
    int bit = 0;
    for (int i = 0; i < order; ++i)
        for (int j = i + 1; j < order; ++j, ++bit) {
            if ((mask >> bit) & 1U) rows[j] |= 1U << i;
            else rows[i] |= 1U << j;
        }
    return rows;
}

// The low site beats only core site 0; the high site loses only to entry.
static Graph with_ports(const Graph& core, int entry, int low, int high) {
    Graph out = core;
    int m = int(core.size()), n = m + low + high;
    out.resize(n);
    for (int j = m; j < n; ++j)
        for (int i = 0; i < j; ++i) {
            bool forward;
            if (i < m) forward = j < m + low ? i != 0 : i == entry;
            else forward = (i < m + low) == (j < m + low);
            if (forward) out[i] |= 1U << j;
            else out[j] |= 1U << i;
        }
    return out;
}

static Count paths(const Graph& g, bool cycles) {
    const int n = int(g.size());
    Row full = (1U << n) - 1;
    std::vector<Count> dp((full + 1) * n, 0);
    for (int i = 0; i < n; ++i)
        if (!cycles || i == 0) dp[(1U << i) * n + i] = 1;
    for (Row used = 1; used < full; ++used) {
        for (Row last = used; last; last &= last - 1) {
            int i = __builtin_ctz(last);
            Count value = dp[used * n + i];
            if (!value) continue;
            for (Row options = g[i] & ~used; options; options &= options - 1) {
                int j = __builtin_ctz(options);
                dp[(used | (1U << j)) * n + j] += value;
            }
        }
    }
    Count total = 0;
    for (int i = 0; i < n; ++i)
        if (!cycles || beats(g, i, 0)) total += dp[full * n + i];
    return total;
}

int main(int argc, char** argv) {
    int m = argc == 2 ? std::atoi(argv[1]) : 5;
    if (m < 1 || m > 6) return 1;
    const int bits = m * (m - 1) / 2;
    for (unsigned mask = 0; mask < (1U << bits); ++mask) {
        auto core = core_rows(m, mask);
        for (int entry = 0; entry <= (m > 1); ++entry) {
            auto base = with_ports(core, entry, 1, 1);
            auto h = paths(base, false), cycles = paths(base, true);
            auto l = paths(with_ports(core, entry, 2, 1), false);
            auto r = paths(with_ports(core, entry, 1, 2), false);
            auto both = paths(with_ports(core, entry, 2, 2), false);
            auto a = (l-h)/2, b = (r-h)/2, c = (both+h-l-r)/4;
            if (l < h || r < h || both+h < l+r ||
                l != h+2*a || r != h+2*b || both != h+2*a+2*b+4*c) return 2;
            std::cout << mask << ' ' << entry << ' ' << h << ' ' << a << ' '
                      << b << ' ' << c << ' ' << cycles << '\n';
        }
    }
}
