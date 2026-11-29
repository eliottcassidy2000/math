// Two transitive blocks, on every eligible pair of sites, in the original
// marked cube and its common one-vertex extension with outgoing mask 238.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Word = std::uint64_t;
using Row = std::array<Word, 11>;
using Matrix = std::array<Row, 11>;
using Rows = std::vector<int>;
constexpr int bound = 120;
constexpr std::array<std::array<int, 2>, 3> edges{{{3,7}, {2,3}, {2,7}}};

Rows tournament(int mask, bool apex) {
    Rows rows = {894,508,504,944,224,448,392,769,16,374};
    for (int k = 0; k < 3; ++k) {
        if (mask & (1 << k)) {
            auto [a,b] = edges[k];
            rows[a] ^= 1 << b;
            rows[b] ^= 1 << a;
        }
    }
    if (apex) {
        for (int v = 0; v < 10; ++v) {
            if (!(238 & (1 << v))) rows[v] |= 1 << 10;
        }
        rows.push_back(238);
    }
    return rows;
}

struct Gap {
    int first, last, count_u, count_v;
};

Matrix words(const Rows& rows, int u, int v) {
    const int size = rows.size();
    auto arc = [&](int a, int b) { return a == size || (rows[a] & (1 << b)); };
    std::vector<int> singletons;
    for (int i = 0; i < size; ++i) if (i != u && i != v) singletons.push_back(i);
    const int n = singletons.size(), full = (1 << n) - 1;
    const int start = n;
    std::vector<Matrix> prefix((full + 1) * (n + 1));
    auto at = [&](int mask, int i) -> Matrix& { return prefix[mask * (n + 1) + i]; };
    at(0,start)[0][0] = 1;
    int front = arc(u,v) ? u : v;
    int back = front == u ? v : u;
    // Between consecutive singletons the quotient word is empty, u, v, or front/back.
    const std::array<Gap,4> gaps{{{size,size,0,0}, {u,u,1,0}, {v,v,0,1}, {front,back,1,1}}};
    Matrix result{};
    for (int mask = 0; mask <= full; ++mask) {
        int used = __builtin_popcount(unsigned(mask));
        for (int i = 0; i <= n; ++i) {
            if (i == start ? mask != 0 : !(mask & (1 << i))) continue;
            int previous = i == start ? size : singletons[i];
            const Matrix& from = at(mask,i);
            for (const Gap& gap : gaps) {
                if (gap.first != size && !arc(previous,gap.first)) continue;
                int last = gap.last == size ? previous : gap.last;
                auto extend = [&](Matrix& dest) {
                    for (int a = 0; a <= used; ++a) {
                        for (int b = 0; b <= used; ++b) {
                            dest[a + gap.count_u][b + gap.count_v] += from[a][b];
                        }
                    }
                };
                if (mask == full) extend(result);
                for (int choices = full ^ mask; choices; choices &= choices - 1) {
                    int j = __builtin_ctz(unsigned(choices));
                    if (arc(last,singletons[j])) extend(at(mask | (1 << j),j));
                }
            }
        }
    }
    if (!result[2][1] || !result[1][2]) throw std::logic_error("missing single-port return");
    return result;
}

using Table = std::array<std::array<Word,bound + 1>,bound + 1>;
Table evaluate(const Matrix& coeff, const std::array<Row,bound + 1>& covers) {
    Table heights{};
    for (int m = 1; m <= bound; ++m) {
        Row reduced{};
        for (int a = 1; a <= 10; ++a) {
            for (int b = 1; b <= 10; ++b) reduced[b] += coeff[a][b] * covers[m][a];
        }
        for (int n = 1; n <= bound; ++n) {
            for (int b = 1; b <= 10; ++b) heights[m][n] += reduced[b] * covers[n][b];
        }
    }
    return heights;
}

using Wide = __uint128_t;
using WideRow = std::array<Wide,11>;
constexpr Wide cap = (Wide(1) << 60) * ((Wide(1) << 61) - 1) + 2;

Wide clipped_product(Wide a, Wide b) {
    if (!b) return 0;
    return a > cap/b ? cap : a*b;
}

Wide exact_or_clipped(const Matrix& coeff, const WideRow& left, const WideRow& right) {
    Wide value = 0;
    for (int a = 1; a <= 10; ++a) for (int b = 1; b <= 10; ++b) {
        value += clipped_product(clipped_product(coeff[a][b],left[a]),right[b]);
        if (value >= cap) return cap;
    }
    return value;
}

int main() {
    std::array<WideRow,bound + 1> exact{};
    exact[0][0] = 1;
    for (int n = 1; n <= bound; ++n) for (int r = 1; r <= 10; ++r) {
        exact[n][r] = clipped_product(r,exact[n-1][r] + exact[n-1][r-1]);
    }
    std::array<Row,bound + 1> covers{};
    covers[0][0] = 1;
    for (int n = 1; n <= bound; ++n) {
        for (int r = 1; r <= 10; ++r) covers[n][r] = r * (covers[n-1][r] + covers[n-1][r-1]);
    }
    const Word midpoint = (Word(1) << 60) * ((Word(1) << 61) - 1);
    for (int family : {0,1,2}) {
        bool apex = family == 2;
        bool square = family == 0;
        std::vector<std::array<int,2>> switches(edges.begin(),edges.end());
        if (square) switches = {{3,4},{0,2}};
        const int corners = 1 << switches.size();
        int charts = 0, hits = 0, exact_lower = 0, exact_upper = 0;
        std::array<long long,8> lower{}, upper{};
        int size = square ? 6 : apex ? 11 : 10;
        for (int u = 0; u < size; ++u) for (int v = u+1; v < size; ++v) {
            std::vector<Table> tables;
            std::vector<Matrix> profiles;
            for (int i = 0; i < corners; ++i) {
                Rows rows;
                if (square) {
                    rows = {42,44,57,48,3,16};
                    for (int k=0; k<2; ++k) if (i & (1<<k)) {
                        auto [a,b]=switches[k];
                        rows[a] ^= 1<<b;
                        rows[b] ^= 1<<a;
                    }
                } else rows = tournament(i,apex);
                Matrix coeff = words(rows,u,v);
                profiles.push_back(coeff);
                tables.push_back(evaluate(coeff,covers));
                if (coeff[1][1] != tables.back()[1][1]) throw std::logic_error("one run");
                for (int m = 1; m <= bound; ++m) for (int n = 1; n <= bound; ++n) {
                    Word value = tables.back()[m][n];
                    lower[i] += value == midpoint - 1;
                    upper[i] += value == midpoint + 1;
                    if (value == midpoint-1 || value == midpoint+1) {
                        Wide real = exact_or_clipped(coeff,exact[m],exact[n]);
                        exact_lower += real == cap-3;
                        exact_upper += real == cap-1;
                    }
                }
            }
            for (int k = 0; k < int(switches.size()); ++k) {
                auto [a,b] = switches[k];
                if (u == a || v == a || u == b || v == b) continue;
                for (int i = 0; i < corners; ++i) {
                    int j = i ^ (1 << k);
                    if (i >= j) continue;
                    ++charts;
                    bool flat = true;
                    for (int r=1;r<=10;++r) for (int s=1;s<=10;++s) {
                        if ((r>1 || s>1) && profiles[i][r][s] != profiles[j][r][s]) flat=false;
                    }
                    if (flat) std::cout<<"flat "<<family<<" "<<i<<" "<<j<<" "<<u<<" "<<v<<"\n";
                    for (int m = 1; m <= bound; ++m) for (int n = 1; n <= bound; ++n) {
                        Word x = tables[i][m][n], y = tables[j][m][n];
                        if ((x == midpoint-1 && y == midpoint+1) || (x == midpoint+1 && y == midpoint-1)) ++hits;
                    }
                }
            }
        }
        long long single_lower = 0, single_upper = 0;
        for (int i = 0; i < 8; ++i) {single_lower += lower[i]; single_upper += upper[i];}
        std::cout << (square ? "25 square" : apex ? "apex 238" : "original") << ": " << charts << " charts, "
                  << 1LL*charts*bound*bound << " tests, " << hits << " paired residues; "
                  << single_lower << " lower and " << single_upper << " upper individual residues; exact: "
                  << exact_lower << " lower, " << exact_upper << " upper\n";
    }
}
