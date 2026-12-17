# Adding both 101 and 103 does not change the seventh-order 101 correction

With seven distinct added primes at least 101, the nonbinary fold-39 density for the 7# wheel is the [generic polynomial](https://github.com/eliottcassidy2000/math/blob/1744cc46676ab9ebcb8bfe1df2e4de9dc15d5824/research/gilbreath-seven-large-primes-exact-fold39-magnitude-density.md) plus, **if 101 is included**,
```
t101 (125 e5(other primes) − 31875 e6(other primes)).
```
Here t101=1/100 and all elementary symmetric polynomials use 1/(q−1). This now includes banks containing *both* 101 and 103, as well as 107 and 109. The large-prime polynomial and the [single-101 case](https://github.com/eliottcassidy2000/math/blob/65b15288bb0f5aa234eef948505ce6374d5174b6/research/ramanujan-gilbreath-seventh-order-prime101-occupancy-correction.md) have separate direct censuses. The new cross correction is zero, value by value, only **after** averaging wheel phases.

For a slot s let E_s add its deletion and Δ_s=E_s−I. With the anchor retained, a positive alias pair a,b contributes Δ_a Δ_b to the correction relative to the ideal single-hit operator; the forbidden anchor alias at z contributes −Δ_z. These operators commute. The total cross term for 101 and 103 is their product applied after the five remaining probes. Both schemes give zero at fewer than five distinct occupied background sites.

## Why only six phase cases remain

A change at slot b cannot affect the fold unless at least b−40 earlier slots have been deleted: otherwise the first 40 survivors are already known. For 103 a positive alias comes no earlier than slot 48, and an anchor alias no earlier than 47. With five background deletions, a positive 103 alias needs all three other slots from the two alias rules deleted before slot 48. An anchor alias needs both the 101 alias slots deleted before slot 47. An alias overlap does not meet that earlier-deletion requirement. Later slots cannot contribute. Thus every surviving term is just a difference across the final 103 slot with all the earlier necessary deletions present.

There are exactly six live configurations. In zero-based phase numbering the positive 103 alias case is at phases 2,23,44; the anchor alias case is at 3,24,45. On full-gap values 0,2,4,6 the signed histogram of phase 2 is (−236,−118,236,118), exactly reversed by phase 3. On values 0,2,4,6,8 phase 23 gives (10,4,−13,−4,3), exactly reversed by phase 24. Phases 44 and 45 each give zero. It would therefore be incorrect to erase the mixed effect before averaging.

The first 48 slots have half-distance span 105 exactly, and the first 49 have span at most 110. At 107 or 109 any extra positive alias ends at slot 49; for it to matter would require nine prior deletions. That can only happen with disjoint double hits from both 101 and 103, the distinct earlier slot of 107 or 109, and four other deletions. The wheel phase check finds no such disjoint configuration. An anchor alias at 49 has at most eight prior deletions and cannot matter. More than one prime hitting slot 49 cannot increase the number of distinct deletions there. Consequently the first 49 slots suffice and every effective interaction is in the six-case census above. Primes at least 113 cannot alias anywhere within those 49 slots. This is a sieve-tail result, not a claim about actual primes.

## Replay

The phase geometry can be checked independently:

~~~js

const W=Array.from({length:209},(_,i)=>i+1).filter(t=>![2,3,5,7].some(p=>t%p===0));
const on=[];
for(let s=0;s<48;s++){
  const X=Array.from({length:50},(_,j)=>(W[(s+j)%48]+210*Math.floor((s+j)/48)-W[s])/2);
  if(X[48]!==105||X[49]>110)throw Error("span");
  const pairs=p=>X.flatMap((a,i)=>X.flatMap((b,j)=>j>i&&b-a===p?[[i,j]]:[]));
  for(const p of [107,109])for(const [u,v] of pairs(p))if(u){
    if(v!==49)throw Error("unexpected earlier collision");
    for(const [a,b] of pairs(101))if(a&&b<v)for(const [c,d] of pairs(103))if(c&&d<v)
      if(new Set([u,a,b,c,d]).size===5)throw Error("live three-prime interaction");
  }
  for(const [a,b] of pairs(101))if(a)for(const [c,d] of pairs(103))
    if(b<d&&c!==a&&c!==b&&d===47+!!c)on.push([s,a,b,c,d]);
}
if(String(on)!=="2,2,47,1,48,3,1,46,0,47,23,2,47,1,48,24,1,46,0,47,44,2,47,1,48,45,1,46,0,47")
 throw Error("mixed support");

~~~

Compile the signed cross census with `g++ -O3 -mavx2 -mbmi -fopenmp`. Its nonzero per-phase entries are printed on stderr in half-gap units, and its total histogram is empty.

~~~cpp
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <vector>
#include <immintrin.h>
#include <cassert>
using Q=uint64_t;
using Hist=std::array<Q,106>;
alignas(32) unsigned char masks[33][32];
Q C(int n,int k){if(k<0||k>n)return 0;Q v=1;for(int i=1;i<=k;i++)v=v*(n-i+1)/i;return v;}
int fold(const unsigned char* a,int par){
  __m256i x=_mm256_loadu_si256((const __m256i*)a), z=_mm256_loadu_si256((const __m256i*)(a+32));
  for(int i=0;i<8;i++){
    auto y=_mm256_alignr_epi8(_mm256_permute2x128_si256(x,z,0x21),x,1);
    x=_mm256_sub_epi8(_mm256_max_epu8(x,y),_mm256_min_epu8(x,y));
    auto zz=_mm256_srli_si256(z,1);
    z=_mm256_sub_epi8(_mm256_max_epu8(z,zz),_mm256_min_epu8(z,zz));
  }
  for(int n=32;n>1;n--){
    if(!(n&3) && _mm256_testz_si256(x,_mm256_load_si256((const __m256i*)masks[n])))return par;
    auto y=_mm256_alignr_epi8(_mm256_permute2x128_si256(x,x,0x81),x,1);
    x=_mm256_sub_epi8(_mm256_max_epu8(x,y),_mm256_min_epu8(x,y));
  }
  return _mm_cvtsi128_si32(_mm256_castsi256_si128(x))&255;
}

using Signed=std::array<long long,106>;
int main(){
 for(int n=0;n<=32;n++)for(int j=0;j<n;j++)masks[n][j]=254;
 std::vector<int> p;for(int i=1;i<210;i++)if(std::gcd(i,210)==1)p.push_back(i);
 std::array<std::array<Signed,7>,48> all{};
 #pragma omp parallel for schedule(dynamic)
 for(int s=0;s<48;s++){
    int v[50];for(int j=0;j<=49;j++)v[j]=(p[(s+j)%48]+210*((s+j)/48)-1)/2;
    auto f=[&](Q del){Q good=((Q(1)<<49)-1)^del;int prev=v[0],par=prev;alignas(32) unsigned char a[64]{};
     for(int j=0;j<40;j++){int ix=__builtin_ctzll(good)+1,x=v[ix];a[j]=x-prev;prev=x;good&=good-1;if(j==7||j==31||j==39)par^=x;}
     return fold(a,par&1);
    };
    for(int i=1;i<48;i++)for(int j=i+1;j<48;j++)if(v[j]-v[i]==101){
      for(int a=0;a<48;a++)for(int b=j+1;b<=48;b++)if(v[b]-v[a]==103&&a!=i&&a!=j&&a<b){
        if(b!=47+(a>0))continue;
        Q R=(Q(1)<<(i-1))|(Q(1)<<(j-1))|(a?(Q(1)<<(a-1)):0),B=Q(1)<<(b-1);
        auto &hist=all[s][5];
        for(Q m=31;m<B;){
         if(!(m&R)){int sign=a?1:-1;hist[f(m|R|B)]+=sign;hist[f(m|R)]-=sign;}
         Q c=m&-m,r=m+c;m=(((r^m)>>2)>>__builtin_ctzll(c))|r;
        }
      }
    }
 }
 for(int i=0;i<48;i++)for(int j=0;j<106;j++)if(all[i][5][j])fprintf(stderr,"phase %d: %d %lld\n",i,j,all[i][5][j]);
 for(int k=5;k<=6;k++){
  Signed h{};for(auto &a:all)for(int j=0;j<106;j++)h[j]+=a[k][j];assert(!std::accumulate(h.begin(),h.end(),0ll));
  for(int j=0;j<106;j++)if(h[j])printf("%d %d %lld\n",k,j,h[j]);
 }
}

~~~
