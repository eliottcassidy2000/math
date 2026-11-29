#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <tuple>
#include <vector>
using Word = std::uint32_t;
using Count = std::int64_t;

struct Heights {Count empty, occupied;};
Heights runs(Word a, Word b, int n) {
    Count state[3][3][2] = {};
    state[0][0][0] = 1;
    for (int i = 0; i < n; ++i) {
        unsigned x = (a >> i) & 1, y = (b >> i) & 1;
        Count next[3][3][2] = {};
        for (int l = 0; l < 3; ++l) for (int m = 0; m < 3; ++m)
            for (int r = 0; r < 2; ++r) {
                Count v = state[l][m][r];
                next[1+x][m][r] += v;
                if (m || x) next[l][1+y][r] += v;
                if (r || y) next[l][m][1] += v;
            }
        for (int l=0;l<3;++l) for (int m=0;m<3;++m)
            for(int r=0;r<2;++r) state[l][m][r] = next[l][m][r];
    }
    Heights h{};
    for (int l=0;l<2;++l) for (int r=0;r<2;++r) {
        h.empty += state[l][0][r]; h.occupied += state[l][1][r];
    }
    return h;
}

using Part = std::pair<Count,Word>;
std::vector<Part> parts(const std::array<Count,32>& w, int start, int len) {
    std::vector<Part> v(1 << len);
    for (Word mask=1;mask<v.size();++mask) {
        int i=__builtin_ctz(mask);
        v[mask] = {v[mask & (mask-1)].first + w[start+i], mask << start};
    }
    return v;
}

int main(int argc,char** argv) {
    int cap = argc==2 ? std::atoi(argv[1]) : 8300;
    if (cap<16 || cap>16385) return 2;
    int L=32-__builtin_clz(cap-2);
    std::vector<std::tuple<int,Word,Word>> witnesses(cap+1);
    for (int n=1; n<=2*L+1; ++n) {
        Word full=(1u<<n)-1;
        // Long reduced spines must start and end with the same mixed column.
        bool long_spine=n>L+1;
        int bstart=long_spine ? n-1-L : 0;
        int blen=long_spine ? L : n;
        int left=blen/2;
        unsigned num_a=1u<<(long_spine ? L : n);
        for (unsigned address=0; address<num_a; ++address) {
            Word a=long_spine ? (full ^ (((1u<<L)-1)<<1)) | (address<<1) : address;
            Word rev=0;
            for(int i=0; i<n; ++i) rev=2*rev + ((a>>i)&1);
            std::array<Count,32> w{};
            Count target=0;
            for(int i=0;i<n;++i) {
                w[i]=1+(rev>>(n-i+1))+((full^a)>>(i+2));
                if (a>>i&1) target+=w[i];
            }
            // Enumerate exactly the second ports satisfying the integral gain equation.
            auto v=parts(w,bstart,left);
            auto u=parts(w,bstart+left,blen-left);
            std::sort(v.begin(),v.end());
            for (auto [utot,umask] : u) for(int gain: {-1,1}) {
                Count needed=target-gain-utot;
                auto it=std::lower_bound(v.begin(),v.end(),Part{needed,0});
                while(it!=v.end() && it->first==needed) {
                    Word b=it->second|umask;
                    ++it;
                    if ((!long_spine && a>=b) || !((a|b)&1) || ((a&b)>>(n-1))) continue;
                    Heights ab=runs(a,b,n), ba=runs(b,a,n);
                    assert(ba.empty-ab.empty==2*gain);
                    Count center=ab.occupied+ba.occupied+(ab.empty+ba.empty)/2;
                    if(center>cap || std::get<0>(witnesses[center]))continue;
                    witnesses[center]=gain==1 ? std::make_tuple(n,a,b) : std::make_tuple(n,b,a);
                }
            }
        }
    }
    int count=0;
    for(int j=0;j<=cap;++j) if(std::get<0>(witnesses[j])) {
        ++count;
        auto [n,a,b]=witnesses[j];
        std::printf("%d %d %u %u\n",j,n,a,b);
    }
    std::fprintf(stderr,"%d distinct midpoints through %d\n",count,cap);
}
