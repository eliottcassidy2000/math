// Enumerate positive skeleton counts for a single fixed pair of top coefficients.
// All inputs small enough for signed 128-bit arithmetic are constructed by SCREEN.py.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <string>
using Wide = __int128_t;
using Vector = std::array<int,8>;
Wide parse(std::string s) {
    Wide x = 0;
    for (char c : s) x = 10*x + (c-'0');
    return x;
}
int main() {
    Vector cap{}, b{};
    std::array<Wide,8> wt{}, low_sum{}, high_sum{};
    std::string s;
    for (int i=1;i<=5;++i) {
        std::cin >> cap[i] >> s;
        wt[i]=parse(s);
        low_sum[i]=low_sum[i-1]+wt[i];
        high_sum[i]=high_sum[i-1]+cap[i]*wt[i];
    }
    int b7, b6;
    while (std::cin >> b7 >> b6 >> s) {
        b[7]=b7;
        b[6]=b6;
        Wide target=parse(s);
        auto visit=[&](auto&& self,int i,Wide remainder)->void {
            if (remainder<low_sum[i] || remainder>high_sum[i]) return;
            if (i==1) {
                b[1]=int(remainder);
                for (int j=1;j<=7;++j) std::cout << b[j] << (j==7 ? '\n' : ' ');
                return;
            }
            Wide lo=remainder-high_sum[i-1];
            int begin=int(std::max<Wide>(1,(lo+wt[i]-1)/wt[i]));
            int end=int(std::min<Wide>(cap[i],(remainder-low_sum[i-1])/wt[i]));
            for (int v=begin;v<=end;++v) {
                b[i]=v;
                self(self,i-1,remainder-v*wt[i]);
            }
        };
        visit(visit,5,target);
    }
}
