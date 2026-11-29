// Read the nine-vertex OCF census on stdin. Enumerate all one-vertex extensions
// at the requested height, preserving BOTH physical neighbors of the same center.
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using Rows = std::array<int, 10>;
using Edge = std::pair<int, int>;
using Table = std::array<Rows, 1024>;
constexpr int old_full = 511;

int path_counts(const Rows& rows, int n, Table& ending) {
    const int full = (1 << n) - 1;
    for (int mask = 1; mask <= full; ++mask) {
        for (int sites = mask; sites; sites &= sites - 1) {
            const int v = __builtin_ctz(sites);
            const int earlier = mask ^ (1 << v);
            int count = earlier == 0;
            for (int pred = earlier & ~rows[v]; pred; pred &= pred - 1)
                count += ending[earlier][__builtin_ctz(pred)];
            ending[mask][v] = count;
        }
    }
    int total = 0;
    for (int v = 0; v < n; ++v) total += ending[full][v];
    return total;
}

Rows flipped(Rows rows, Edge edge) {
    auto [i, j] = edge;
    rows[i] ^= 1 << j;
    rows[j] ^= 1 << i;
    return rows;
}

struct Census {
    int center, step;
    int parents = 0, centers = 0, left = 0, right = 0, both = 0;
    int smaller_both = 0, independent = 0, disjoint = 0;
    Table ending{}, starting{}, scratch{};

    void inspect(const Rows& rows, int n) {
        assert(path_counts(rows, n, scratch) == center);
        std::vector<Edge> low, high;
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                const int h = path_counts(flipped(rows, {i, j}), n, scratch);
                if (h == center - step) low.emplace_back(i, j);
                if (h == center + step) high.emplace_back(i, j);
            }
        }
        if (n == 9) {
            smaller_both += !low.empty() && !high.empty();
            return;
        }
        ++centers;
        left += !low.empty();
        right += !high.empty();
        if (!low.empty() && !high.empty()) {
            ++both;
            bool restores = false, apart = false;
            for (Edge l : low) {
                for (Edge r : high) {
                    restores |= path_counts(flipped(flipped(rows, l), r), n, scratch) == center;
                    apart |= l.first != r.first && l.first != r.second &&
                             l.second != r.first && l.second != r.second;
                }
            }
            independent += restores;
            disjoint += apart;
            for (int mask : rows) std::cout << mask << ' ';
            std::cout << "left " << low[0].first << ' ' << low[0].second
                      << " right " << high[0].first << ' ' << high[0].second << '\n';
        }
    }

    void extend(const Rows& rows, int known) {
        ++parents;
        const int initial = path_counts(rows, 9, ending);
        assert(initial == known);
        if (initial == center) inspect(rows, 9);
        Rows dual{};
        for (int v = 0; v < 9; ++v) dual[v] = old_full ^ rows[v] ^ (1 << v);
        path_counts(dual, 9, starting);

        // Boundary term W[i][j] counts a pair of nonempty paths partitioning
        // the old vertices, the first ending at i and the second starting at j.
        int w[9][9]{};
        for (int m = 1; m < old_full; ++m) {
            for (int u = m; u; u &= u - 1) {
                const int i = __builtin_ctz(u);
                for (int v = old_full ^ m; v; v &= v - 1) {
                    const int j = __builtin_ctz(v);
                    w[i][j] += ending[m][i] * starting[old_full ^ m][j];
                }
            }
        }
        for (int mask = 0; mask <= old_full; ++mask) {
            int h = 0;
            for (int i = 0; i < 9; ++i) {
                if (mask & (1 << i)) h += starting[old_full][i];
                else {
                    h += ending[old_full][i];
                    for (int v = mask; v; v &= v - 1) h += w[i][__builtin_ctz(v)];
                }
            }
            if (h == center) {
                Rows grown = rows;
                grown[9] = mask;
                for (int i = 0; i < 9; ++i)
                    if (!(mask & (1 << i))) grown[i] |= 1 << 9;
                inspect(grown, 10);
            }
        }
    }
};

int main(int argc, char** argv) {
    const int scale = argc == 2 ? std::atoi(argv[1]) : 3;
    if (scale != 3 && scale != 9 && scale != 27) return 2;
    Census census{63 * scale, 2 * scale};
    std::string line;
    int records = 0;
    while (std::getline(std::cin, line)) {
        std::istringstream fields(line);
        std::string bits, height;
        if (!(fields >> bits >> height) || bits.size() != 36 || height.substr(0, 2) != "H=")
            return 2;
        ++records;
        const int h = std::stoi(height.substr(2));
        if (h > census.center) continue;
        Rows rows{};
        int index = 0;
        for (int i = 0; i < 9; ++i) {
            for (int j = i + 1; j < 9; ++j) {
                if (bits[index++] == '1') rows[i] |= 1 << j;
                else rows[j] |= 1 << i;
            }
        }
        census.extend(rows, h);
    }
    assert(records == 191536);
    std::cout << "parents centers left right both: " << census.parents << ' '
              << census.centers << ' ' << census.left << ' ' << census.right
              << ' ' << census.both << '\n';
    std::cout << "nine-site both, ten-site independent, ten-site disjoint: "
              << census.smaller_both << ' ' << census.independent << ' ' << census.disjoint << '\n';
}
