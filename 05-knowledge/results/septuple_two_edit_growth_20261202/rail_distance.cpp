// Input: tournament outmasks, with the distinguished vertex supplied as argv[1].
// Output: minimum exterior disagreements for each number of interface errors.
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <vector>

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    std::vector<int> rows;
    for (int row; std::cin >> row;) rows.push_back(row);
    int n = int(rows.size()) - 1, x = std::atoi(argv[1]);
    if (x < 0 || x > n || n < 1 || n > 13) return 2;
    int full = (1 << n) - 1;
    auto drop = [x](int bits) {return (bits & ((1 << x)-1)) | ((bits >> (x+1)) << x);};
    int expected = drop(rows[x]);
    std::vector<int> exterior;
    for (int i = 0; i <= n; ++i) if (i != x) exterior.push_back(drop(rows[i]));
    std::vector<int> optimum(n+1, n*n), dp(full+1), switched(n);
    for (int outgoing = 0; outgoing <= full; ++outgoing) {
        int incoming = full ^ outgoing;
        for (int i = 0; i < n; ++i)
            switched[i] = exterior[i] ^ ((incoming >> i & 1) ? outgoing : incoming);
        for (int mask = 1; mask <= full; ++mask) {
            int best = n*n;
            for (int sites = mask; sites; sites &= sites-1) {
                int last = __builtin_ctz(unsigned(sites)), rest = mask ^ (1 << last);
                best = std::min(best, dp[rest] + __builtin_popcount(unsigned(switched[last] & rest)));
            }
            dp[mask] = best;
        }
        int errors = __builtin_popcount(unsigned(outgoing ^ expected));
        optimum[errors] = std::min(optimum[errors], dp[full]);
    }
    for (int cost : optimum) std::cout << cost << " ";
    std::cout << "\n";
}
