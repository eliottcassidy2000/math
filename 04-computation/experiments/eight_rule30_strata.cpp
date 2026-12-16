// C++17. Read the 2^23 byte center file used by eight_rule30_mergers.py.
// Signed four-corner sums grouped by the first differing bit on each axis.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

using i64 = std::int64_t;
void check(bool b) { if (!b) std::abort(); }
constexpr int maxk=11;
using Grid=std::array<std::array<i64,maxk+1>,maxk+1>;

int valuation(int x, int k) { return x ? __builtin_ctz(unsigned(x)) : k; }
i64 pairs(int v,int k) {
    return (i64(1)<<k) * (v==k ? 1 : 1<<(k-1-v));
}

Grid scores(int k, const std::vector<int>& a) {
    Grid t{};
    const int n=1<<k;
    alignas(64) int p[1<<maxk];
    // When i=j or s=t' the product is one. Handle the overlap once.
    for (int u=0;u<=k;++u) t[u][k]=t[k][u]=pairs(u,k)*n;
    for (int i=0;i<n;++i) for (int j=0;j<i;++j) {
        int u=valuation(i^j,k);
        for (int s=0;s<n;++s) p[s]=a[i*n+s]*a[j*n+s];
        // p[s] is a sum over columns equal to s mod 2^(v+1).
        // Cross its two child classes, then retain their sum for the parent.
        for (int v=k-1;v>=0;--v) {
            int h=1<<v;
            int z=0;
            for (int s=0;s<h;++s) {
                z+=p[s]*p[s+h];
                p[s]+=p[s+h];
            }
            t[u][v]+=4*i64(z);  // two orders of each pair
        }
    }
    for (int u=0;u<=k;++u) for (int v=0;v<=k;++v)
        check(std::abs(t[u][v])<=pairs(u,k)*pairs(v,k));
    return t;
}

Grid direct(int k,const std::vector<int>& a) {
    int n=1<<k;
    Grid b{};
    for (int i=0;i<n;i++) for (int j=0;j<n;j++)
        for (int s=0;s<n;s++) for (int t=0;t<n;t++)
            b[valuation(i^j,k)][valuation(s^t,k)]+=a[i*n+s]*a[j*n+s]*a[i*n+t]*a[j*n+t];
    return b;
}

int main(int argc,char** argv) {
    check(argc==2);
    auto* in=std::fopen(argv[1],"rb");
    check(in!=nullptr);
    std::vector<unsigned char> f(1<<23);
    check(std::fread(f.data(),1,f.size(),in)==f.size() && std::fgetc(in)==EOF);
    std::fclose(in);
    check(*std::max_element(f.begin(),f.end())==1);
    for(int k=1;k<=maxk;++k) {
        int n=1<<k;
        std::vector<int> a(n*n);
        for(int i=0;i<n;++i) for(int j=0;j<n;++j)
            a[i*n+j]=1-2*f[n*n+i+n*j];
        auto t=scores(k,a);
        if(k<=5) check(t==direct(k,a));
        i64 g=0;
        for(const auto& row:t) for(auto z:row) g+=z;
        if(k==maxk) {
            check(g==17172272960LL);
            for(int u=0;u<=k;++u) {
                for(int v=0;v<=k;++v)
                    std::printf("%lld%c",static_cast<long long>(t[u][v]),v==k?'\n':' ');
            }
        }
        if(k<=6) {
            for(int i=0;i<n;++i) for(int j=0;j<n;++j) {
                a[i*n+j]=__builtin_parity(unsigned(i&j)) ? -1 : 1;
            }
            auto h=scores(k,a);
            i64 sum=0;
            for(const auto& row:h) for(auto z:row) sum+=z;
            check(sum==i64(n)*n*n);
            std::fill(a.begin(),a.end(),1);
            auto b=scores(k,a);
            for(int u=0;u<=k;++u) for(int v=0;v<=k;++v)
                check(b[u][v]==pairs(u,k)*pairs(v,k));
        }
    }
}
