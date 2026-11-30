#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Rows = std::vector<int>;

void require(bool condition, const char *message) {
    if (!condition) throw std::runtime_error(message);
}

bool beats(const Rows &rows, int u, int v) {
    return (rows[u] & (1 << v)) != 0;
}

int paths(const Rows &rows) {
    int n = static_cast<int>(rows.size());
    require(n > 0 && n <= 9, "unsupported order");
    int dp[512][9] = {};
    const int all = (1 << n) - 1;
    for (int i = 0; i < n; ++i) dp[1 << i][i] = 1;
    for (int mask = 1; mask < all; ++mask) {
        for (int i = 0; i < n; ++i) {
            if (!dp[mask][i]) continue;
            for (int next = rows[i] & ~mask; next; next &= next - 1) {
                const int bit = next & -next;
                dp[mask | bit][__builtin_ctz(static_cast<unsigned>(bit))] += dp[mask][i];
            }
        }
    }
    return std::accumulate(dp[all], dp[all]+n, 0);
}

Rows induced(const Rows &rows, const Rows &labels) {
    Rows result(labels.size());
    for (size_t i = 0; i < labels.size(); ++i)
        for (size_t j = 0; j < labels.size(); ++j)
            if (beats(rows, labels[i], labels[j])) result[i] |= 1 << j;
    return result;
}

// Contract the prescribed consecutive block u,v into one vertex.
// Its allowed entering arcs end at u, and its allowed exiting arcs start at v.
int using_ordered_pair(const Rows &rows, int u, int v) {
    Rows labels;
    for (int i = 0; i < static_cast<int>(rows.size()); ++i)
        if (i != u && i != v) labels.push_back(i);
    Rows contracted = induced(rows, labels);
    int block = static_cast<int>(labels.size());
    contracted.push_back(0);
    for (int i = 0; i < block; ++i) {
        if (beats(rows, labels[i], u)) contracted[i] |= 1 << block;
        if (beats(rows, v, labels[i])) contracted[block] |= 1 << i;
    }
    return paths(contracted);
}

std::array<int,3> direct(const Rows &rows, int old_from, int old_to) {
    require(beats(rows, old_from, old_to), "marked old edge");
    Rows order(rows.size());
    std::iota(order.begin(), order.end(), 0);
    std::array<int,3> cells{}; // common, old only, new only
    do {
        int kind = 0;
        bool valid = true;
        for (size_t i = 1; i < order.size(); ++i) {
            int u = order[i-1], v = order[i];
            if (u == old_from && v == old_to) kind = 1;
            else if (u == old_to && v == old_from) kind = 2;
            else if (!beats(rows, u, v)) { valid = false; break; }
        }
        if (valid) ++cells[kind];
    } while (std::next_permutation(order.begin(), order.end()));
    require(cells[0]+cells[1] == paths(rows), "ordinary DP mismatch");
    require(cells[1] == using_ordered_pair(rows, old_from, old_to), "old contraction");
    require(cells[2] == using_ordered_pair(rows, old_to, old_from), "new contraction");
    return cells;
}

void examples() {
    const Rows seed{14,60,56,48,33,1};
    const Rows at105{78,60,56,48,33,65,30};
    const Rows at121five{14,60,120,112,33,65,19};
    const Rows at121three{314,508,505,496,480,448,385,1,128};
    const Rows initial{0,1,2,3,4,5};
    Rows spine{0,1,3,4,6,7};
    require(paths(seed)==23 && induced(at105,initial)==seed &&
            induced(at121five,initial)==seed && induced(at121three,spine)==seed,
            "labelled common source");
    for (const auto &step : {std::pair<int,int>{2,37}, {5,73}, {8,121}}) {
        spine.push_back(step.first);
        require(paths(induced(at121three,spine)) == step.second, "extension path");
    }
    require(direct(at105,6,2) == std::array<int,3>{79,26,30}, "105 to 109");
    require(direct(at121five,6,1) == std::array<int,3>{64,57,5}, "union 126");
    require(direct(at121three,0,3) == std::array<int,3>{100,21,3}, "union 124");
}

void census() {
    constexpr std::array<int,10> totals{0,0,0,1,1,6,35,353,6008,178133};
    std::array<int,10> seen{};
    std::array<std::array<int,4>,10> flags{};
    std::string line;
    while (std::cin >> line) {
        int n = 3;
        while (n <= 9 && n*(n-1)/2 < static_cast<int>(line.size())) ++n;
        require(n<=9 && n*(n-1)/2==static_cast<int>(line.size()), "nauty order");
        Rows rows(n);
        size_t index = 0;
        for (int i=0; i<n; ++i) for (int j=i+1; j<n; ++j) {
            char c = line[index++];
            require(c=='1' || c=='0', "expected upper-triangle text from gentourng");
            if (c=='1') rows[i] |= 1 << j;
            else rows[j] |= 1 << i;
        }
        ++seen[n];
        if (paths(rows) != 121) continue;
        int flag = 0;
        for (int i=0; i<n; ++i) for (int j=0; j<n; ++j) {
            if (!beats(rows,j,i)) continue;
            int gain = using_ordered_pair(rows,i,j);
            if (gain==3) flag |= 1;
            if (gain==5) flag |= 2;
        }
        ++flags[n][flag];
        for (int i=0; i<n; ++i) std::cout << (i ? " " : "") << rows[i];
        std::cout << '\n';
    }
    require(seen==totals, "supply all strong classes of each order 3 through 9");
    std::array<std::array<int,4>,10> expected{};
    expected[7]={2,0,2,0}; expected[8]={0,0,4,0}; expected[9]={2,2,0,0};
    require(flags==expected, "121 census flags");
}

int main(int argc, char **argv) {
    examples();
    if (argc==2 && std::string(argv[1])=="--census") census();
    else {
        require(argc==1, "unexpected argument");
        std::cout << "Verified common 23-path seed and all three disjoint cell counts.\n";
    }
}
