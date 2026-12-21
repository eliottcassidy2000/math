# Thirty-two million Gilbreath right edges: sharp rows 247 and 248

The [two-million right-edge replay](https://github.com/eliottcassidy2000/math/blob/d4d28d7b4b3b328816e42438ae7f6c488216d8f5/research/weil-gilbreath-two-million-right-edges-sharp-161-170.md) extends to **32,000,000 consecutive half-gaps starting from prime 3**, ending at **613,651,393**. All 32,000,000 old edges pass the no-overload test and pay their actual following half-gap, including the next prime 613,651,429. The first gap 3→5 is one in half-gap units and separately initializes the induction. This is not a proof at infinite horizon.

| Old edges checked | Last edge prime | First common binary row | Sharp total-payment width | Sharp next-gap-only width |
|---:|---:|---:|---:|---:|
| 1,048,576 | 16,290,089 | 146 | 151 | 140 |
| 2,097,152 | 34,136,077 | 161 | 170 | 160 |
| 4,194,304 | 71,378,621 | 161 | 170 | 160 |
| 8,388,608 | 148,948,157 | 174 | 177 | 169 |
| 16,777,216 | 310,248,343 | 238 | 242 | 223 |
| 32,000,000 | 613,651,393 | 247 | 248 | 223 |

At the new sharp edge **436,278,079**, the driver at zero-based depth 246 equals 2, violating binarity there. Its overload demand is 219. The first 247 entries give budget 218, and exactly one binary bit at depth 247 supplies the missing unit. The next half-gap alone is only 6. The largest next-gap-only width, 223, first occurs at **191,912,783**, where the next half-gap is 124.

The 32-million replay has **exactly one** edge needing any payment beyond the common 247-row binary horizon: that same sharp edge. The single bit comes from the parity of the next-older raw half-gap, **436,272,731→436,272,743** (half-gap 6), because the depth-247 Pascal stencil has coefficient one on its oldest input. Its other terms are already determined by the 247 newest exact half-gaps. Thus modulo the known binary horizon, one additional raw parity read is sufficient for the whole scan, and necessary in the free-old-parity model: flipping just that oldest parity would otherwise make the finite width insufficient. This one-read count does not price establishing the empirical horizon or computing the nonbinary demands. At the eight-million horizon 174, six old edges need older parity and each needs just one unit.

## Exact replay and sharpness

At an old right edge d, write P_i for the sum strictly before i and S_w for the first w entries. Reversing an absolute fold expands the acceptable interval [0,M] to [0,M+d_i] whenever d_i≤M. This is equivalent to the demand P_i+2d_i≤1+S_w. Maximize the demand over drivers exceeding one (binary drivers always meet the suffix inequality). Also require the actual next half-gap to be at most 1+S_w. The replay updates a literal truncated right edge from each consecutive prime, obtains the exact demand, and binary searches the smallest sufficient width. Since the measured width and horizon are strictly less than the truncation 384, the uniform binary row in the verified finite triangle implies every deeper row is binary. No omitted nonbinary driver can raise a recorded demand.

Compile the following as C++17 with optimization. Run with `32000000 247` or `8388608 174`; the arguments are the number of old edges and the depth whose remaining parity payment to audit. The integer sieve stops at the next prime after the last old edge. In the output a row record gives zero-based binary horizon as one plus the highest nonbinary depth. A width record prints edge index, edge prime, width, overload demand, driver depth, next gap, and budgets just before and at the width.

```cpp
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
int main(int argc,char** argv){
 const int H=argc>2?std::atoi(argv[2]):174; int total=0, maxdef=0;
 const int Q=argc>1?std::atoi(argv[1]):8388608, W=384;
 if(Q<1||Q>32000000)return 9;
 const double q=Q+5.0;
 const int N=static_cast<int>(std::ceil(q*(std::log(q)+std::log(std::log(q)))))+20;
 std::vector<uint32_t> sieve((static_cast<unsigned>(N)>>6)+2);
 auto test=[&](int i){return (sieve[i>>6]>>(i>>1&31))&1U;};
 for(int i=3;i<=N/i;i+=2) if(!test(i)) for(int j=i*i;j<=N;j+=2*i) sieve[j>>6]|=1U<<(j>>1&31);
 int E[W]={}, P[W+1]={}, maxH=0,maxW=0,maxG=0,old=3,c=0,peak=0,at=-1,bad=0;
 for(int z=5;z<=N;z+=2) if(!test(z)){
   int x=(z-old)/2;
   if(c){
     const int K=std::min(c,W),d=std::max(peak,x);
     auto width=[&](int v){return static_cast<int>(std::lower_bound(P,P+K+1,v-1)-P);};
     int w=width(d),g=width(x);
     if(K>=H&&d>P[H]+1){int deficit=d-P[H]-1; ++total; if(deficit>maxdef){maxdef=deficit;std::cout<<"parity "<<c<<" "<<old<<" "<<deficit<<" "<<peak<<" "<<x<<" "<<w<<"\n";}}
     if(w>K)++bad;
     if(w>maxW&&w<=K){maxW=w;std::cout<<"width "<<c<<" "<<old<<" "<<w<<" "<<peak<<" "<<at<<" "<<x<<" "<<(w?P[w-1]+1:0)<<" "<<P[w]+1<<"\n";}
     if(g>maxG&&g<=K){maxG=g;std::cout<<"gap "<<c<<" "<<old<<" "<<g<<" "<<x<<"\n";}
     if(!(c&(c-1)))std::cout<<"prefix "<<c<<" "<<old<<" "<<maxH<<" "<<maxW<<" "<<maxG<<" "<<bad<<std::endl;
     if(c==Q){std::cout<<"final "<<z<<" "<<bad<<" parityExceptions "<<total<<" maxDeficit "<<maxdef<<std::endl;return bad?3:0;}
   }
   ++c;
   peak=0;at=-1;
   for(int k=0;k<std::min(c,W);k++){
      const int old=E[k];E[k]=x;P[k+1]=P[k]+x;
      if(x>1){
        if(P[k]+2*x>peak){peak=P[k]+2*x;at=k;}
        if(k+1>maxH){maxH=k+1;std::cout<<"row "<<c<<" "<<z<<" "<<maxH<<" "<<x<<"\n";}
      }
      x=std::abs(x-old);
   }
   old=z;
 }
 return 2;
}
```

Finitely many windows work here. In the opposite direction, the [wheel-admissible packet construction](https://github.com/eliottcassidy2000/math/blob/7d89c98794e9ed40a35783612d8a868b060445f8/research/erdos-gilbreath-wheel-admissible-right-edge-mass-collapse.md) would force arbitrarily large next-gap-only windows on the genuine prime tape under the prime-tuples conjecture, without contradicting this finite replay. Thus the reported 248 should not be treated as a candidate universal fixed cutoff.
