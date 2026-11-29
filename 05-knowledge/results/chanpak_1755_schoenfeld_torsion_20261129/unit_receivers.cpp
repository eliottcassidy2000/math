// Read the --contacts transcript of roots_cube.cpp (depth 2, hand 0, cross 0).
// Compute the cover coefficient at every unused site of every gap-two exit.
#include <array>
#include <cstdint>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using Row = std::array<std::int64_t,7>;
using Rows = std::array<int,12>;
using Wide = __int128_t;
constexpr Wide mid = (Wide(1)<<60)*((Wide(1)<<61)-1);
constexpr Wide cap = mid+2;

Rows model(int mask, int other, int route) {
    Rows rows{894,508,504,944,224,448,392,769,16,374};
    if (route) {
        const int v = route == 2 ? 3 : 7;
        rows[2] ^= 1 << v;
        rows[v] ^= 1 << 2;
    }
    for (int i = 0; i < 10; ++i) {
        if (!(mask & (1<<i))) rows[i] |= 1<<10;
        if (!(other & (1<<i))) rows[i] |= 1<<11;
    }
    rows[10] = mask | (1<<11);
    rows[11] = other;
    return rows;
}

Row profile(const Rows& rows, int port) {
    constexpr int n=11, full=(1<<n)-1;
    std::array<int,n> sites{};
    for (int i=0,k=0;i<12;++i) if (i!=port) sites[k++]=i;
    std::vector<std::array<Row,n>> dp(full+1);
    for (int i=0;i<n;++i) {
        dp[1<<i][i][0]=1;
        dp[1<<i][i][1]=bool(rows[port] & (1<<sites[i]));
    }
    Row profile{};
    for (int m=1;m<=full;++m) for (int old=m;old;old&=old-1) {
        int i=__builtin_ctz(unsigned(old));
        const Row& src=dp[m][i];
        bool into_port=rows[sites[i]] & (1<<port);
        if (m==full) {
            for (int r=1;r<=6;++r) profile[r]+=src[r]+(into_port ? src[r-1] : 0);
            continue;
        }
        for (int rem=full^m;rem;rem&=rem-1) {
            int j=__builtin_ctz(unsigned(rem));
            Row& dest=dp[m|(1<<j)][j];
            if (rows[sites[i]] & (1<<sites[j])) {
                for (int r=0;r<=6;++r) dest[r]+=src[r];
            }
            if (into_port && (rows[port] & (1<<sites[j]))) {
                for (int r=1;r<=6;++r) dest[r]+=src[r-1];
            }
        }
    }
    return profile;
}

using Pascal = std::array<std::array<Wide,7>,121>;
Wide clipped_product(Wide a, Wide b) { return !b ? 0 : a>cap/b ? cap : a*b; }

int main() {
    Pascal bin{};
    bin[0][0]=1;
    std::array<Wide,121> fact{};
    fact[0]=1;
    for (int n=1;n<=120;++n) {
        fact[n]=clipped_product(fact[n-1],n);
        bin[n][0]=1;
        for(int r=1;r<=6;++r) bin[n][r]=bin[n-1][r-1]+bin[n-1][r];
    }
    int units=0, charts=0, contiguous=0, flat=0, survivors=0, latent=0, max_size=0;
    std::string line;
    while (std::getline(std::cin,line)) {
        std::istringstream s(line);
        std::string kind;
        int m,q,route,root,h,k;
        if (!(s>>kind) || kind!="unit" || !(s>>m>>q>>route>>root>>h>>k) || root) continue;
        ++units;
        if ((route!=2 && route!=4) || std::abs(h-k)!=2) throw std::logic_error("wrong unit");
        for(int p=0;p<12;++p) {
            if(p==2 || p==(route==2 ? 3 : 7)) continue;
            ++charts;
            Row a=profile(model(m,q,0),p), b=profile(model(m,q,route),p);
            if (a[1]!=h || b[1]!=k) throw std::logic_error("wrong word profile");
            if (!a[2] && !b[2]) { ++contiguous; continue; }
            if (a[2]==b[2]) ++flat;
            // Beyond size 120 even one two-run word would overshoot.
            bool wrote_profile = false;
            for (int n=1;n<=120;++n) {
                bool positive=true, negative=true;
                Wide first=0;
                for (int j=0;j<6 && j<n;++j) {
                    Wide v=0;
                    for(int r=j+1;r<=6 && r<=n;++r) v+=(b[r]-a[r])*bin[n-1-j][r-1-j];
                    if (!j) first=v;
                    positive &= v>=0;
                    negative &= v<=0;
                }
                if ((positive && first>2) || (negative && first< -2)) continue;
                max_size=std::max(max_size,n);
                Wide upper_a=0,upper_b=0;
                for(int r=1;r<=6 && r<=n;++r) {
                    upper_a+=a[r]*bin[n-1][r-1]; upper_b+=b[r]*bin[n-1][r-1];
                }
                if (clipped_product(fact[n],std::min(upper_a,upper_b))<mid-1) continue;
                ++latent;
                Wide lower=clipped_product(std::max(a[2],b[2]),(Wide(1)<<n)-2);
                if (lower>mid+1) continue;
                ++survivors;
                if (!wrote_profile) {
                    std::cout<<"profile "<<m<<" "<<q<<" "<<route<<" "<<p;
                    for (int r=1;r<=6;++r) std::cout<<" "<<a[r];
                    for (int r=1;r<=6;++r) std::cout<<" "<<b[r];
                    std::cout<<"\n";
                    wrote_profile = true;
                }
                std::cout<<"survivor "<<m<<" "<<q<<" "<<route<<" "<<p<<" "<<n<<"\n";
            }
        }
    }
    if (units!=458 || charts!=4580) throw std::logic_error("incomplete input transcript");
    std::cout<<"units "<<units<<", charts "<<charts<<", contiguous "<<contiguous
             <<", equal nontrivial two-run coefficients "<<flat<<", max size through 120 "
             <<max_size<<", surviving after upper bound "<<latent<<", final "<<survivors<<"\n";
}
