// Read all 6-by-6 bicoloured graphs in graph6 format. Report the exact range
// endpoints of B6 for each permanent B7 among cuts with a five-matching.
#include <algorithm>
#include <array>
#include <bit>
#include <climits>
#include <iostream>
#include <numeric>
#include <string>

using Scores = std::array<int, 6>;
using Cofactors = std::array<Scores, 6>;

int scalar(const Scores& a, const Scores& b) {
    return std::inner_product(a.begin(), a.end(), b.begin(), 0);
}

struct Extremes {
    int graphs = 0, low = INT_MAX, high = 0;
};

int main() {
    const Scores increasing{1,2,3,4,5,6}, decreasing{6,5,4,3,2,1};
    std::array<Extremes, 721> by_permanent;
    std::string line;
    int graphs = 0;
    while (std::getline(std::cin, line)) {
        if (line.size() != 12 || line.front() != 75) return 1;
        Scores rows{};
        int edges = 0, bit = 0;
        for (int j = 1; j < 12; ++j) {
            for (int i = 0; i < j; ++i, ++bit) {
                if (((line[1+bit/6]-63) >> (5-bit%6)) & 1) {
                    if (j < 6 || i >= 6) return 1;
                    rows[i] |= (1 << (j-6));
                    ++edges;
                }
            }
        }
        ++graphs;
        Cofactors minors{};
        for (int omit = 0; omit < 6; ++omit) {
            std::array<int, 64> dp{};
            dp[0] = 1;
            for (int mask = 0; mask < 63; ++mask) {
                if (!dp[mask]) continue;
                int row = std::popcount(static_cast<unsigned>(mask));
                if (row == 5) {
                    minors[omit][std::countr_zero(static_cast<unsigned>(63 ^ mask))] = dp[mask];
                    continue;
                }
                if (row >= omit) ++row;
                for (int choices = rows[row] & ~mask; choices; choices &= choices - 1)
                    dp[mask | (choices & -choices)] += dp[mask];
            }
        }
        int permanent = 0, mass = 0;
        for (int j=0; j<6; ++j)
            if (rows[0] & (1 << j)) permanent += minors[0][j];
        for (const auto& row : minors)
            mass += std::accumulate(row.begin(),row.end(),0);
        if (!mass) continue;
        auto& record = by_permanent[permanent];
        ++record.graphs;
        const int offset = (48-edges)*permanent;
        // Optimising the weights of each row separately relaxes the common
        // score vector on the other side. Discard only known interior ranges.
        Scores lows{}, highs{};
        for (int i=0; i<6; ++i) {
            auto sorted = minors[i];
            std::sort(sorted.begin(),sorted.end());
            lows[i] = scalar(sorted,decreasing);
            highs[i] = scalar(sorted,increasing);
        }
        std::sort(lows.begin(),lows.end());
        std::sort(highs.begin(),highs.end());
        const bool seek_low = offset+scalar(lows,decreasing) < record.low;
        const bool seek_high = offset+scalar(highs,increasing) > record.high;
        if (!seek_low && !seek_high) continue;
        auto upper = increasing;
        do {
            Scores values{};
            for (int i=0; i<6; ++i) values[i] = scalar(minors[i],upper);
            std::sort(values.begin(),values.end());
            if (seek_low) record.low = std::min(record.low,offset+scalar(values,decreasing));
            if (seek_high) record.high = std::max(record.high,offset+scalar(values,increasing));
        } while (std::next_permutation(upper.begin(),upper.end()));
    }
    std::cerr << graphs << " colour-preserving graph classes\n";
    std::cout << "B7 classes_with_five_returns min_B6 max_B6\n";
    for (int p=0; p<=720; ++p) {
        const auto& entry = by_permanent[p];
        if (entry.graphs)
            std::cout << p << ' ' << entry.graphs << ' ' << entry.low << ' ' << entry.high << '\n';
    }
}
