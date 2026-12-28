// Exhaust all ternary lifts of selected three-block addresses modulo 1597^2.
// The 30 normalized coefficients come from the Python register replay.
#include <algorithm>
#include <cstdio>
#include <utility>
#include <vector>

using namespace std;

constexpr int p = 1597, M = p*p, T = 6561;
constexpr long long Q = 25366448111847648LL;
using Offset = pair<int,int>;

int main() {
    long long d[30];
    for (auto& v : d) if (scanf("%lld", &v) != 1) return 2;
    vector<Offset> bank[5];
    bank[0].emplace_back(0,0);
    long long qm = 1, qt = 1;
    for (int n = 0; n < 4; n++) {
        for (auto [a,b] : bank[n]) for (long long v : d)
            bank[n+1].emplace_back((a+qt*(v%T))%T, (b+qm*(v%M))%M);
        qm = qm*(Q%M)%M;
        qt = qt*(Q%T)%T;
    }
    for (int n : {7,8}) {
        const int K = n == 7 ? 2187 : T;
        vector<vector<int>> high(K);
        for (auto [a,b] : bank[n-4]) high[a*qt%K].push_back(b*qm%M);
        for (int base : {23,0}) {
            if (n == 7 && base == 0) continue;
            vector<Offset> low;
            for (auto [a,b] : bank[4]) if (a%27 == base) low.emplace_back(a,b);
            int lo = 1000000, hi = 0, worst = 0, best = M+1, ar = 0, ah = 0;
            long long missing = 0;
            vector<unsigned char> count(M);
            for (int r = base; r < K; r += 27) {
                fill(count.begin(),count.end(),0);
                for (auto [a,b] : low) if (a%81 == r%81) {
                    const auto& v = high[(r-a%K+K)%K];
                    for (int c : v) {
                        int x = b+c;
                        if (x >= M) x -= M;
                        count[x]++;
                    }
                }
                int sum = 0, num = 0;
                for (int x = 0; x < M; x++) {
                    int m = count[x];
                    if (m < lo) {lo = m; ar = r; ah = x;}
                    hi = max(hi,m);
                    sum += m;
                    num += (m == 0);
                }
                // A byte wrap would reduce this independently known total.
                if (sum != (n == 7 ? 10000000 : 100000000)) return 3;
                worst = max(worst,num);
                best = min(best,num);
                missing += num;
            }
            printf("%d %d %d %d %d %d %d %d %lld\n",n,base,lo,hi,ar,ah,best,worst,missing);
        }
    }
}
