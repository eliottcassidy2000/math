// Search all flat 29 words at E61 admitting a second root-contact change of size <= D.
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <string>
using I=__int128_t;
using Word=unsigned long long;
constexpr int U=299,G=59,H=162;
constexpr I E=(I(1)<<60)*((I(1)<<61)-1);
I pow2(int k){return I(1)<<k;}
struct State {I h,u; int e;};
State step(State s,bool k){return k?State{s.h+s.u-s.e,2*s.u-G,G}:State{s.h,2*s.u,0};}

template<class Pred> I first_true(I lo,I end,Pred test){
    while(lo<end){I m=lo+(end-lo)/2;if(test(m))end=m;else lo=m+1;}
    return lo;
}
void scan(int n,int i,I D){
    I a=pow2(i);
    int ell=n-1-i;
    I qmin=ell ? (ell==1?2:pow2(ell-1)) : 0;
    I qmax=(i?a:0)+(ell?pow2(ell):0);
    I c=U*a-(i?0:23);
    if(c-G*qmin < -D || c-G*qmax>D) return;
    I kmin=std::max(qmin,(c-D+G-1)/G), kmax=std::min(qmax,(c+D)/G);
    if(kmin>kmax)return;
    auto F=[&](I k,I v){return 2*(U*a-G*v)*(k-v);};
    I vmax=std::min(a-1,kmax);
    I errlo=E-D-H-U*a,errhi=E+D-H+4*U*a+G*kmax;
    I lo=first_true(0,vmax+1,[&](I v){return v>=kmin || F(kmin,v)<=errhi;});
    I stop=first_true(lo,vmax+1,[&](I v){return F(kmax,v)<errlo;});
    if(stop==lo) return;
    // The E61 bounds above isolate i=55 and ell=58, both native Word widths.
    if(i>=63 || ell>=63) std::abort();
    Word tested=0, modular=0, hits=0;
    for(Word v=static_cast<Word>(lo);v<static_cast<Word>(stop);++v) {
        State p{H,U,23};
        for(int j=i-1;j>=0;--j) p=step(p,(v>>j)&1);
        for(int bit=0;bit<=1;++bit) {
            State s=step(p,bit);
            I t=E-s.h;
            I ymin=std::max(ell?pow2(ell-1):I(0),(t+s.u-1)/s.u);
            I ymax=std::min(pow2(ell)-1,t/(s.u-G));
            for(I y=ymin;y<=ymax;++y) {
                I d=c-G*(v+(v&1)+y+(y&1));
                if(d < -D || d>D)continue;
                ++tested;
                if((t-s.u*y)%G)continue;
                ++modular;
                State f=s;
                for(Word z=static_cast<Word>(y);z;z>>=1) f=step(f,z&1);
                if(f.h==E) {
                    ++hits;std::cout<<"HIT, reverse prefix "<<v<<" bit "<<bit<<" suffix "
                                    <<static_cast<Word>(y)<<" change "<<static_cast<long long>(d)<<"\n";
                }
            }
        }
    }
    std::cout<<"width "<<n<<" site "<<i<<" prefix interval "<<static_cast<Word>(lo)<<".."
             <<static_cast<Word>(stop-1)<<" bounded candidates "<<tested<<" modular "<<modular
             <<" hits "<<hits<<"\n";
}
int main(int argc,char**argv){
    auto bound=argc>1?std::stoll(argv[1]):1000000000LL;
    if(bound<0 || bound>1000000000000LL)return 2;
    // Either side is within 'bound' of E61, so canonical width is 113 or 114.
    for(int n: {113,114})for(int i=0;i<n;++i)scan(n,i,bound);
}
