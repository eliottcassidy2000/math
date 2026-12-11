// Restricted joint Walsh variance and within-cell quartets for Q((px+b)/q).
// c++ -O3 -std=c++17 native_residual.cpp -o /tmp/native-residual
// /tmp/native-residual h r p q b
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using I = std::int64_t;
using U = std::uint32_t;

struct Point {
    U low_input, low_output, high_output;
    int sign;
};

int main(int argc, char** argv) {
    if (argc != 6) return 2;
    const int h = std::stoi(argv[1]), r = std::stoi(argv[2]);
    const I p = std::stoll(argv[3]), q = std::stoll(argv[4]), b = std::stoll(argv[5]);
    if (r < 1 || r > 11 || h < r || h > 25 || !(p & 1) || q <= 0 ||
        !(q & 1) || p < -1000 || p > 1000 || q > 1000 || b < -1000 || b > 1000)
        throw std::invalid_argument("require 1<=r<=11, r<=h<=25 and small odd p,q");
    const U n=1u<<h, m=1u<<r;
    std::vector<U> code{0};
    for (U len=1; len<=n; len*=2) {
        std::vector<U> next(2*len);
        for (U x=0; x<len; ++x) {
            next[2*x]=2*code[x];
            next[2*x+1]=1+2*code[(3*x+2)&(len-1)];
        }
        code.swap(next);
    }
    // Newton inversion in the unsigned 32-bit ring suffices at all supported widths.
    U inv=1;
    for (int i=0; i<5; ++i) inv*=2-static_cast<U>(q)*inv;
    const U slope=static_cast<U>(p)*inv, offset=static_cast<U>(b)*inv;
    std::vector<I> intercept(m);
    std::vector<U> count(m), word(m);
    for (U x=0; x<m; ++x) {
        I current=p*x+b;
        for (int j=0; j<r; ++j) {
            if (current%2) {
                word[x]|=1u<<j;
                ++count[x];
                current=(3*current+q)/2;
            } else current/=2;
        }
        intercept[x]=current;
    }
    std::vector<I> kernel(m*m), walsh(m*m);
    for (U x=0; x<m; ++x)
        for (U y=0; y<m; ++y)
            if (count[x]==count[y] && intercept[x]==intercept[y])
                ++kernel[(x^y)*m+(word[x]^word[y])];
    I kernel_sq=0;
    for (I entry:kernel) kernel_sq+=entry*entry;
    I fourth=0;
    std::vector<Point> pts(m);
    std::vector<int> hist(m*m);
    std::vector<U> touched;
    for (U base=0; base<n; base+=m) {
        for (U x=0; x<m; ++x) {
            const U full=code[(slope*(base+x)+offset)&(2*n-1)];
            pts[x]={x,full&(m-1),(full&(n-1))>>r,full&n?-1:1};
        }
        std::sort(pts.begin(),pts.end(),[](Point a,Point b){ return a.high_output<b.high_output; });
        for (U from=0; from<m;) {
            U to=from+1;
            while (to<m && pts[from].high_output==pts[to].high_output) ++to;
            std::int64_t length=to-from;
            fourth+=length*length;
            walsh[0]+=length;
            for (U i=from; i<to; ++i)
                for (U j=i+1; j<to; ++j) {
                    U key=(pts[i].low_input^pts[j].low_input)*m+
                          (pts[i].low_output^pts[j].low_output);
                    int sign=pts[i].sign*pts[j].sign;
                    // A signed bucket may return to zero; repeated resets are harmless.
                    if (!hist[key]) touched.push_back(key);
                    fourth+=4*(2*hist[key]*sign+1);
                    hist[key]+=sign;
                    walsh[key]+=2*sign;
                }
            for (U key:touched) hist[key]=0;
            touched.clear();
            from=to;
        }
    }
    I error=0;
    for (U key=0; key<m*m; ++key)
        error+=std::abs(walsh[key]-kernel[key]*(n/m));
    std::cout<<"h="<<h<<" r="<<r<<" sigma2="<<kernel_sq<<"/"<<I(m)*m
             <<" diagonal="<<fourth<<"/"<<I(n)*n
             <<" covariance_l1_error="<<error<<"/"<<n<<"\n";
}
