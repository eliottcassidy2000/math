// For every free contact row, retain the root systems whose slope differences have rank at most one.
// Input: S rows from the nine- or ten-site census. Output: multiplicity, then four (h,e,u,g) states.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <string>
#include <vector>

constexpr int max_sites = 11;
using Rows = std::array<int, max_sites>;
using Stats = std::array<int, 4 * max_sites>;
using Grid = std::vector<Stats>;
using Four = std::array<std::array<int, 4>, 4>;

int first(int mask) { return __builtin_ctz(static_cast<unsigned>(mask)); }

Stats registers(const Rows& rows, int n) {
    static std::array<Rows, 1 << max_sites> ends{}, starts{};
    static std::array<int, 1 << max_sites> h{};
    h[0] = 1;
    const int full = (1 << n) - 1;
    for (int mask = 1; mask <= full; ++mask) {
        h[mask] = 0;
        for (int bits = mask; bits; bits &= bits - 1) {
            int i = first(bits), rest = mask ^ (1 << i);
            int end = (rest == 0), start = end;
            for (int s = rest & ~rows[i]; s; s &= s - 1) end += ends[rest][first(s)];
            for (int s = rest & rows[i]; s; s &= s - 1) start += starts[rest][first(s)];
            ends[mask][i] = end;
            starts[mask][i] = start;
            h[mask] += end;
        }
    }
    Stats result{};
    for (int i = 0; i < n; ++i) {
        result[4*i] = h[full];
        result[4*i+1] = ends[full][i];
        result[4*i+3] = h[full ^ (1 << i)];
    }
    for (int mask = 1; mask <= full; ++mask)
        for (int bits = mask; bits; bits &= bits - 1) {
            int i = first(bits);
            result[4*i+2] += h[full ^ mask] * starts[mask][i];
        }
    return result;
}

Grid free_contacts(const std::string& word, int n) {
    Rows core{};
    for (int i = 0, slot = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j, ++slot) {
            if (word[slot] == '1') core[i] |= 1 << j;
            else core[j] |= 1 << i;
        }
    int full = (1 << n) - 1;
    Grid values(full + 1);
    for (int x = 0; x <= full; ++x) {
        if (__builtin_popcount(static_cast<unsigned>(x)) <= 2) {
            auto rows = core;
            rows[n] = full ^ x;
            for (int v = 0; v < n; ++v) if (x & (1 << v)) rows[v] |= 1 << n;
            values[x] = registers(rows, n + 1);
        } else {
            // Third Boolean differences vanish because a path or split path uses at most two new arcs.
            int i = x & -x, j = (x-i) & -(x-i), k = (x-i-j) & -(x-i-j);
            for (int d = 0; d < 4*(n+1); ++d)
                values[x][d] = values[x-i][d] + values[x-j][d] + values[x-k][d]
                               - values[x-i-j][d] - values[x-i-k][d] - values[x-j-k][d]
                               + values[x-i-j-k][d];
        }
    }
    return values;
}

using Count = std::int64_t;
struct Third {
    Count at_first=0, beyond_first=0, flat=0;
};

bool square(const std::array<Count,4>& h) {
    Count a=h[1]-h[0], b=h[2]-h[0];
    return (a==2 || a==-2) && (b==2 || b==-2) && h[3]==h[0]+a+b;
}

void third_gate(const Four& f, Third& result, int sign, bool first_bit) {
    Count scale=1;
    if (!first_bit) {
        bool pinned=false;
        for (int k=1; k<4; ++k) {
            Count det=Count(f[0][2])*f[k][3] - Count(f[k][2])*f[0][3];
            Count rhs=sign*(f[k][3]-f[0][3]);
            if (!det && rhs) return;
            if (!det) continue;
            if (rhs%det) return;
            scale=rhs/det;
            if (scale<2 || (scale&(scale-1))) return;
            pinned=true;
            break;
        }
        if (!pinned) {
            for (int p=0;p<2;++p) {
                std::array<Count,4> values;
                for (int k=0;k<4;++k) values[k]=f[k][0]-p*f[k][1];
                if (square(values)) ++result.flat;
            }
            return;
        }
    }
    Count numerator=f[0][2]*scale-(first_bit?f[0][1]:0)-sign;
    if (numerator<0 || numerator%(2*f[0][3])) return;
    Count z=numerator/f[0][3];
    for (const auto& r:f)
        if (r[2]*scale-(first_bit?r[1]:0)-r[3]*z!=sign) return;
    if (first_bit) ++result.at_first;
    else ++result.beyond_first;

}

int main(int argc, char** argv) {
    std::map<Four, int> survivors;
    std::int64_t total = 0, excluded = 0;
    Third gate;
    bool test_cube = argc>1 && std::string(argv[1])=="--third";
    std::string tag, word;
    int n, bottom, e, f;
    while (std::cin >> tag && tag == "S") {
        std::cin >> n >> bottom >> word >> e >> f;
        assert(n == 9 || n == 10);
        std::array<Grid, 4> corners;
        for (int c = 0; c < 4; ++c) {
            auto w = word;
            if (c & 1) w[e] = (w[e] == '1' ? '0' : '1');
            if (c & 2) w[f] = (w[f] == '1' ? '0' : '1');
            corners[c] = free_contacts(w, n);
            assert(corners[c][0][0] == bottom + 2 * __builtin_popcount(static_cast<unsigned>(c)));
        }
        for (int x = 0; x < (1 << n); ++x) for (int root = 0; root <= n; ++root) {
            Four entries;
            std::int64_t du[4], dg[4];
            bool independent = false;
            for (int c = 0; c < 4; ++c) {
                for (int d = 0; d < 4; ++d) entries[c][d] = corners[c][x][4*root+d];
                du[c] = entries[c][2] - entries[0][2];
                dg[c] = entries[c][3] - entries[0][3];
                for (int k = 1; k < c; ++k)
                    if (du[k]*dg[c] != dg[k]*du[c]) independent = true;
            }
            if (test_cube) for (int gain : {-2,2}) {
                third_gate(entries, gate, gain, true);
                third_gate(entries, gate, gain, false);
            }
            ++total;
            if (independent) ++excluded;
            else ++survivors[entries];
        }
    }
    std::cerr << "placements " << total << ", rank two " << excluded << ", distinct remaining "
              << survivors.size() << '\n';
    if (test_cube) {
        std::cout << "admissible first gates " << gate.at_first << ", later gates " << gate.beyond_first
                  << ", flat exceptions " << gate.flat << '\n';
        assert(!gate.at_first && !gate.beyond_first && !gate.flat);
        return 0;
    }
    for (const auto& entry : survivors) {
        std::cout << entry.second;
        for (auto row : entry.first) for (int x : row) std::cout << ' ' << x;
        std::cout << '\n';
    }
}
