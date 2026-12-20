// Direct product at F3 through F5. Synthetic paired cycles and occupied sites.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>

using U = std::uint64_t;
using Row = std::vector<U>;
void check(bool b) {
    if (!b) throw std::logic_error("four-bit control failed");
}
U mul(U a, U b, U p) {
    return U((__uint128_t(a)*b)%p);
}
U power(U x, U e, U p) {
    U r = 1;
    for (;e; e >>= 1, x=mul(x,x,p)) if (e&1) r=mul(r,x,p);
    return r;
}
U height(U x) { return __builtin_parityll(x-1); }

void product(int k) {
    U p=(U(1)<<k)+1, L=(p-1)/(4*k), u=27;
    U J=1+(U(1)<<(k/2)), c=mul(power(3,L,p), power(J,4*k-1,p),p);
    U phi=(k==32?640ULL*6700416:p-1);
    U v=power(u,phi-1,p), d=power(c,phi-1,p);
    U side=height(u)^height(v)^height(c)^height(d)^height(mul(u,d,p))^height(mul(v,c,p));
    // Explicit support of the two flip indicators.
    std::array<U,5> sites={1,u,v,d,mul(u,d,p)};
    auto rep=[&](U x) {
        U m=x;
        for (int i=1;i<2*k;i++) { x=2*x%p; m=std::min(m,x); }
        return m;
    };
    std::set<U> affected;
    for (U x:sites) affected.insert(rep(x));
    U count=0,total=0;
    auto add=[&](U x) {
        U h=height(x);
        total+=(h^height(mul(x,c,p))) & (h^height(mul(x,u,p)));
        ++count;
    };
    if (k<32) {
        for (U x=1;x<p;x++) if (x==rep(x)) add(x);
    } else {
        // As in fermat_27_five.cpp, choose a representative mod 641
        // before lifting. The remaining multiples of 641 use mod 6700417.
        for (U b:{641,6700417}) {
            std::vector<bool> seen(b);
            for (U t=1;t<b;t++) if (!seen[t]) {
                U x=t;
                for (int i=0;i<2*k;i++) {
                    check(!seen[x]); seen[x]=true; x=2*x%b;
                }
                if (b==641) for (U a=t;a<p;a+=b) add(a);
                else add(641*t);
            }
        }
    }
    check(count==2*L);
    std::array<U,4> bits{};
    for (int mask=0;mask<4;mask++) {
        bits[mask]=total&1;
        for (U x:affected) {
            auto term=[&](int m) {
                auto h=[&](U a) {
                    return height(a) ^ U((m&1) && rep(a)==rep(1))
                                     ^ U((m&2) && rep(a)==rep(u));
                };
                return (h(x)^h(mul(x,c,p))) & (h(x)^h(mul(x,u,p)));
            };
            bits[mask]^=term(0)^term(mask);
        }
    }
    check((bits[0]^bits[1]^bits[2]^bits[3])==(k==32));
    check((bits[0]^bits[1]^side)==(k==32));
    if (k<32) check(side==0 && std::count(bits.begin(),bits.end(),1)==4);
    std::cout<<"k "<<k<<" product ones "<<total<<" four ";
    for (U b:bits) std::cout<<b;
    std::cout<<" side "<<side<<" selected "<<bits[2*side]<<bits[2*side+1]<<"\n";
}

int rank(std::vector<Row> a, int width) {
    int i=0;
    for (int j=0;j<width;j++) {
        auto bit=[&](int r) {return (a[r][j/64]>>(j%64))&1;};
        int pivot=i;
        while (pivot<int(a.size()) && !bit(pivot)) ++pivot;
        if (pivot==int(a.size())) continue;
        std::swap(a[i],a[pivot]);
        for (int r=i+1;r<int(a.size());r++) if (bit(r)) {
            for (int l=j/64;l<int(a[i].size());l++) a[r][l]^=a[i][l];
        }
        ++i;
    }
    return i;
}
void paired(int alpha, int b, int L, int a) {
    int m=alpha*b;
    std::vector<Row> all;
    for (int sign:{1,-1}) {
        std::vector<Row> matrix(2*m, Row((2*m+63)/64));
        auto mark=[&](int r,int offset,int cross) {
            int j=(r/m^cross)*m+((r+offset)%m+m)%m;
            matrix[r][j/64]^=U(1)<<(j%64);
        };
        for (int r=0;r<2*m;r++) for (int s:{-1,1}) {
            mark(r,s*a,0);
            mark(r,s*sign*L,1);
            mark(r,s*(sign*L-a),1);
        }
        int expected=2*m-alpha-2-2*(std::gcd(b,a)+std::gcd(b,L-sign*a)-2);
        check(rank(matrix,2*m)==expected);
        all.insert(all.end(),matrix.begin(),matrix.end());
    }
    check(rank(all,2*m)==2*m-alpha-2-2*(std::gcd(b,a)-1));
}

// Distinct sites, including nonunits. No primality assumption in the sum.
void occupancy(int k) {
    U p=(U(1)<<k)+1;
    std::vector<U> xs(p-1);
    std::iota(xs.begin(),xs.end(),U(1));
    U g=27;
    for (int j=0;j<=k;j++) {
        U parity=0;
        for (U x:xs) parity^=height(x)^height(mul(mul(g,(p+1)/2,p),x,p));
        check(parity==(xs.size()&1) && parity==U(j==k));
        for (U& x:xs) x=mul(x,x,p);
        std::sort(xs.begin(),xs.end());
        xs.erase(std::unique(xs.begin(),xs.end()),xs.end());
        g=mul(g,g,p);
    }
}
void composite_image() {
    // Image of a product of fields is a Cartesian product of images.
    U counts[33]={};
    for (U& n:counts) n=1;
    for (U p:{641,6700417}) {
        std::vector<U> a(p);
        std::iota(a.begin(),a.end(),U(0));
        for (int j=0;j<=32;j++) {
            counts[j]*=a.size();
            for (U& x:a) x=mul(x,x,p);
            std::sort(a.begin(),a.end());
            a.erase(std::unique(a.begin(),a.end()),a.end());
        }
    }
    for (int j=0;j<=32;j++) check(((counts[j]-1)&1)==U(j>=7));
    std::cout<<"F5 nonzero sites j=6,7,8: "<<counts[6]-1<<" "<<counts[7]-1<<" "<<counts[8]-1<<"\n";
}
int main() {
    for (int k:{8,16,32}) product(k);
    int cases=0;
    for (int alpha:{4,8,16,32}) for (int b=1;b<26;b+=2)
        for (int L:{1024,2048,4096}) for (int a:{1,3,5,9}) {
            paired(alpha,b,L,a);
            ++cases;
        }
    std::cout<<"paired rank cases "<<cases<<"\n";
    for (int k:{8,16}) occupancy(k);
    composite_image();
}
