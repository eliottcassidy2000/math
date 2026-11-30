// Read nauty gentourng default (unbroken upper-triangle bit strings) at one order.
// Output maximum counts of paths ending in U or starting in L and ending in U.
#include <algorithm>
#include <bit>
#include <iostream>
#include <string>
#include <vector>

int main(int argc, char** argv) {
    if (argc != 2) return 1;
    const int n = std::stoi(argv[1]), full = (1 << n) - 1;
    if (n < 2 || n > 8) return 1;
    std::vector<int> best_end(n+1), best_cross(n+1), in(n), dp((1<<n)*n);
    std::string word;
    int classes = 0;
    while (std::cin >> word) {
        if (int(word.size()) != n*(n-1)/2) return 1;
        std::fill(in.begin(), in.end(), 0);
        int digit = 0;
        for (int i=0; i<n; ++i) for (int j=i+1; j<n; ++j) {
            if (word[digit] != '0' && word[digit] != '1') return 1;
            if (word[digit++] == '1') in[j] |= 1 << i;
            else in[i] |= 1 << j;
        }
        int ends[8][8]{};
        for (int start=0; start<n; ++start) {
            for (int subset=1; subset<=full; ++subset) {
                if (!(subset & (1 << start))) continue;
                for (int bits=subset; bits; bits &= bits-1) {
                    int bit=bits & -bits, end=std::countr_zero(unsigned(bit));
                    int prev=subset^bit;
                    int value=(prev==0 && end==start);
                    if (end!=start) {
                        for (int before=prev & in[end]; before; before &= before-1)
                            value+=dp[n*prev+std::countr_zero(unsigned(before))];
                    }
                    dp[n*subset+end]=value;
                }
            }
            for (int end=0; end<n; ++end) ends[start][end]=dp[n*full+end];
        }
        for (int side=0; side<=full; ++side) {
            int any=0, cross=0;
            for (int j=0; j<n; ++j) if (side & (1<<j)) {
                for (int i=0; i<n; ++i) {
                    any+=ends[i][j];
                    if (!(side & (1<<i))) cross+=ends[i][j];
                }
            }
            int u=std::popcount(unsigned(side));
            best_end[u]=std::max(best_end[u],any);
            best_cross[u]=std::max(best_cross[u],cross);
        }
        ++classes;
    }
    for (int u=0; u<=n; ++u)
        std::cout << n << ' ' << u << ' ' << classes << ' ' << best_end[u]
                  << ' ' << best_cross[u] << '\n';
}
