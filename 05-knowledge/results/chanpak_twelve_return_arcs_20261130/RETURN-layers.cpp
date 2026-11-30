// All ratios for one additional marked cycle, by order and cut, and
// ratios for a pack of several additional cycles, on the same tournament.
#include <algorithm>
#include <array>
#include <bit>
#include <iostream>
#include <numeric>
#include <string>

constexpr int max_n = 9, masks = 1 << max_n;
using Ends = std::array<int, max_n>;
int index(int x) { return std::countr_zero(unsigned(x)); }

int main(int argc, char** argv) {
    if (argc != 2 && argc != 3) return 1;
    bool emit_profiles = argc == 3 && std::string(argv[2])=="profiles";
    if (argc == 3 && !emit_profiles) return 1;
    int n = std::stoi(argv[1]);
    if (n<2 || n>max_n) return 1;
    int full=(1<<n)-1, classes=0;
    int best_num[max_n][5][5]{}, best_den[max_n][5][5]{};
    std::string word;
    while (std::cin >> word) {
        if (int(word.size())!=n*(n-1)/2) return 1;
        ++classes;
        Ends incoming{};
        int digit=0;
        for (int i=0;i<n;++i) for (int j=i+1;j<n;++j) {
            if (word[digit]!='0' && word[digit]!='1') return 1;
            if (word[digit++]=='1') incoming[j]|=1<<i;
            else incoming[i]|=1<<j;
        }
        std::array<Ends,masks> paths{}, rooted{};
        std::array<int,masks> h{}, cycles{};
        for (int s=1;s<=full;++s) {
            int start=s & -s;
            for (int bits=s; bits; bits&=bits-1) {
                int bit=bits&-bits, end=index(bit), prev=s^bit;
                int p=!prev, r=!prev;
                for (int b=prev & incoming[end]; b; b&=b-1) {
                    int i=index(b);
                    p+=paths[prev][i];
                    if (bit!=start) r+=rooted[prev][i];
                }
                paths[s][end]=p;
                rooted[s][end]=r;
                h[s]+=p;
                if (incoming[index(start)] & bit) cycles[s]+=r;
            }
        }
        // The number of supports through a mark is at most 2^(n-1).
        // Enumerate unordered packs using the least remaining exterior bit:
        // leave it to the residual, or assign it to one supported cycle.
        for (int v=0;v<n;++v) {
            int vbit=1<<v, ext=full^vbit;
            Ends totals{};
            auto pack=[&](auto&& self,int available,int occupied,int count,int ways)->void {
                if (!available) {
                    totals[count]+=ways*h[full^occupied];
                    return;
                }
                int first=available & -available, rest=available^first;
                self(self,rest,occupied,count,ways);
                for (int extra=rest; extra; extra=(extra-1)&rest) {
                    int group=extra|first, c=cycles[group|vbit];
                    if (c) self(self,available^group,occupied|group,count+1,ways*c);
                }
            };
            pack(pack,ext,0,0,1);
            int cut=std::min(std::popcount(unsigned(incoming[v])),
                             n-1-std::popcount(unsigned(incoming[v])));
            int rank=0;
            for (int r=1;r<=(n-1)/2;++r) if (totals[r]) rank=r;
            if (emit_profiles) {
                int profile[8]{n,cut,rank,totals[0],totals[1],totals[2],totals[3],totals[4]};
                std::cout.write(reinterpret_cast<const char*>(profile),sizeof(profile));
                continue;
            }
            for (int r=1;r<=(n-1)/2;++r) {
                if (!best_den[cut][rank][r] || 1LL*totals[r]*best_den[cut][rank][r]>1LL*best_num[cut][rank][r]*h[full]) {
                    best_num[cut][rank][r]=totals[r];
                    best_den[cut][rank][r]=h[full];
                }
            }
        }
    }
    if (emit_profiles) return 0;
    for (int c=0;c<=(n-1)/2;++c) for (int k=0;k<=c;++k) for (int r=1;r<=(n-1)/2;++r) {
        int a=best_num[c][k][r], b=best_den[c][k][r], d=std::gcd(a,b);
        if (!d) continue;
        std::cout<<n<<' '<<c<<' '<<k<<' '<<r<<' '<<classes<<' '<<a/d<<' '<<b/d<<'\n';
    }
}
