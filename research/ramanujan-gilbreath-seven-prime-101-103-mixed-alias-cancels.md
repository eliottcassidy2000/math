# The mixed 101–103 alias cancels on the seventh-order fold-39 histogram

The [prime-101 correction](https://github.com/eliottcassidy2000/math/blob/65b15288bb0f5aa234eef948505ce6374d5174b6/research/ramanujan-gilbreath-seventh-order-prime101-occupancy-correction.md) changes the coefficient of e₇ by −31,875 when 101 and six other primes ≥107 are present. Replacing one of those six primes by **103** leaves the **entire output histogram unchanged** (with the change of weights in e_j understood). The mixed correction vanishes after averaging over the 48 base phases. It need not vanish in a single phase.

## Why only six phases can matter

As before the test uses the first 40 survivors after the anchor and at most five ordinary deletion reports plus one from each of 101 and 103. Number old candidates from 0, the anchor. All ordinary primes ≥107 are distinct on the first 48 slots, including the anchor, since slot 48 is at physical distance 210. Inside slots 0–47, 103 can alias only the anchor with slot 47, just as in the [103-only case](https://github.com/eliottcassidy2000/math/blob/a10aec9f75b558370bb469362b06537ee2502f17/research/ramanujan-gilbreath-seven-prime-103-anchor-alias-is-inert.md). There are two ways for its difference from the one-hit model to become visible when 101 is also present:

1. In phases **3, 24, 45**, prime 101 can delete old slots 1 and 46 together. Prime 103's nominal hit at slot 47 is prohibited by the anchor. This prohibition affects the output only when the five ordinary reports all hit distinct earlier sites disjoint from the forced pair. With the nominal hit the fortieth survivor is then slot 48; without it the fortieth survivor is slot 47. The real contribution is the 47-survivor value minus the 48-survivor value.
2. In phases **2, 23, 44**, prime 101 can delete slots 2 and 47 together, while prime 103 hits both slots 1 and 48. The 48 hit was not represented in the nominal model. It affects the output only if all five ordinary primes hit distinct sites among slots 1–47 outside those three forced sites. Then the final survivor moves from slot 48 to slot 49, so the correction has the reverse sign.

Verify the two phase lists by checking ordinary distances 202 and 206 on the initial 50 sites in each wheel phase. No other alias can affect the output: reaching slot 48 requires eight deletions in 1–47, so all seven primes must already hit there and 101 must supply two. Reaching slot 49 then requires that one of those already active primes also hit 48. Its possible distance from an earlier slot is at most 208; the only relevant alias at 48 is the second case above. Once in that case the old slot 49 is at distance 214 from the anchor, so 107 cannot hit it together with a positive earlier site, and the anchor is protected. Neither 101 nor 103 has a third hit. Thus a 49th-slot evaluation is sufficient even when an ordinary prime is 107.

## Signed count

Aggregate the two edits over five distinct ordinary-hit sites. The unweighted changes in the nonbinary histogram (full-gap units) are:

| Phase | 4 | 6 | 8 |
|---:|---:|---:|---:|
|2|236|118|0|
|3|−236|−118|0|
|23|−13|−4|3|
|24|13|4|−3|
|44,45|0|0|0|

No higher magnitude changes. Each mask carries the same factor 5! times the product of the seven prime weights; hence this mixed coefficient vanishes bin by bin. The binary bins also cancel: the same comparison counts all masks, and recording the exact folded output (rather than only ≥2) gives zero for half-gap values 0 and 1 as well. The wheel result says nothing about the actual prime wall.

The calculation is a useful [shared-address check](https://github.com/eliottcassidy2000/abstract-structures/blob/4f81f2f31a2f82200acdf1d380662eaba16dad12/abstract-concepts/phase-keys-and-common-suffix-masks.md): one alias is harmless in isolation but changes individual outputs in a joint window. Only the signed phase census permits dropping it from the density.

## Replay

The following is the exact phase scanner. Compile with `g++ -O3 -march=native -fopenmp -std=c++17 g39.cpp -o g39`, using BMI2 for the compact mask. Output uses half-gap units.

```cpp
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <vector>
#if defined(__AVX2__)
#include <immintrin.h>
#endif
using Hist=std::array<unsigned long long,105>;
int fold(unsigned char* a){
#if defined(__AVX512BW__)
 for(int n=40;n>1;n--){
   auto x=_mm512_loadu_si512(a), y=_mm512_loadu_si512(a+1);
   auto z=_mm512_sub_epi8(_mm512_max_epu8(x,y),_mm512_min_epu8(x,y));
   _mm512_storeu_si512(a,z);
 }
#elif defined(__AVX2__)
 for(int n=40;n>1;n--){
  auto x=_mm256_loadu_si256((const __m256i*)a), y=_mm256_loadu_si256((const __m256i*)(a+1));
  if(n>33){
   auto z=_mm_loadu_si128((const __m128i*)(a+32)),w=_mm_loadu_si128((const __m128i*)(a+33));
   _mm_storeu_si128((__m128i*)(a+32),_mm_sub_epi8(_mm_max_epu8(z,w),_mm_min_epu8(z,w)));
  }
  _mm256_storeu_si256((__m256i*)a,_mm256_sub_epi8(_mm256_max_epu8(x,y),_mm256_min_epu8(x,y)));
 }
#else
 for(int n=40;n>1;n--)for(int j=0;j<n-1;j++)a[j]=abs(int(a[j+1])-int(a[j]));
#endif
 return a[0];
}

int read(const int*v,uint64_t d){
 uint64_t good=((uint64_t(1)<<49)-1)^d;int prev=v[0];alignas(32) unsigned char row[65]{};
 for(int k=0;k<40;k++){int j=__builtin_ctzll(good)+1,x=v[j];row[k]=x-prev;prev=x;good&=good-1;}
 return fold(row);
}
using HS=std::array<long long,20>;

int main(){
 std::vector<int> p;for(int i=1;i<210;i++)if(std::gcd(i,210)==1)p.push_back(i);
 std::array<HS,48> all{};
 #pragma omp parallel for schedule(dynamic)
 for(int s:std::array<int,6>{2,3,23,24,44,45}){
  int v[50];for(int j=0;j<=49;j++)v[j]=(p[(s+j)%48]+210*((s+j)/48)-1)/2;
  bool A=s==2||s==23||s==44;
  uint64_t forced=A?((1ull<<0)|(1ull<<1)|(1ull<<46)):((1ull<<0)|(1ull<<45));
  uint64_t endA=1ull<<(A?47:46), slots=(endA-1)&~forced;
  uint64_t extra=1ull<<(A?47:46), end=1ull<<__builtin_popcountll(slots); auto &hist=all[s];
  for (uint64_t m=31;m<end;) {
   const uint64_t d=_pdep_u64(m,slots)|forced;
   int y=read(v,d|extra),x=read(v,d);
   hist[x]-=A?1:-1;
   hist[y]+=A?1:-1;
   const uint64_t b=m&-m,r=m+b;m=(((r^m)>>2)>>__builtin_ctzll(b))|r;
  }
 }
 HS sum{};
 for(int s=0;s<48;s++){bool nz=false;for(int j=0;j<20;j++)if(all[s][j])nz=true;if(!nz)continue;
 printf("phase %d",s);for(int j=0;j<20;j++)if(all[s][j]){printf(" %d:%lld",j,all[s][j]);sum[j]+=all[s][j];}puts("");}
 printf("total");for(int j=0;j<20;j++)if(sum[j])printf(" %d:%lld",j,sum[j]);puts("");
}

```


## Pointwise cancellation after reanchoring

The cancellation can be checked **mask by mask**, not just by comparing histogram totals. Pair old phases 2→3, 23→24 and 44→45, using old site 1 as the second anchor. This sends every other marked position j to j−1; the hit controlled by 103 is exactly the former slot 48 in both descriptions, now slot 47 in the reanchored frame. The same five ordinary hit masks correspond bijectively. The two input half-gap lists have identical entries except the first one, changed by the old first half-gap; their subsequent exposed-edge updates therefore see exactly the same neighboring drive.

For each mask compute both terminal values, with the last controlled slot kept or deleted. The two anchors have the **same signed two-atom change** for all 1,086,008 masks in each of the three pairings. In the first pairing the two terminal values themselves always agree. In the second and third they disagree on 17 and 354 masks, respectively, but then toggling the controlled slot moves neither value, so both signed changes are zero. This is a finite reanchoring bijection, not an assumption that translating the anchor always preserves the absolute-difference edge.

Replace the existing `main` with the following independent paired replay (keep `read` above it). Its three lines are `2 1086008 1086008 0`, `23 1086008 1085991 0`, and `44 1086008 1085654 0`.

```cpp
int main(){
 std::vector<int> p;for(int i=1;i<210;i++)if(std::gcd(i,210)==1)p.push_back(i);
 unsigned long long disagree[48]{},same[48]{}, pairs[48]{};
 #pragma omp parallel for schedule(dynamic)
 for(int s:std::array<int,3>{2,23,44}){
  int v[50],u[50];for(int j=0;j<=49;j++){v[j]=(p[(s+j)%48]+210*((s+j)/48)-1)/2;u[j]=(p[(s+1+j)%48]+210*((s+1+j)/48)-1)/2;}
  uint64_t forced=1ull|2ull|(1ull<<46), slots=((1ull<<47)-1)&~forced, end=1ull<<__builtin_popcountll(slots),extra=1ull<<47;
  for(uint64_t m=31;m<end;){
   uint64_t d=_pdep_u64(m,slots)|forced;
   int x=read(v,d),y=read(v,d|extra),a=read(u,d>>1),b=read(u,(d|extra)>>1);
   if(!((y==x&&a==b)||(y==b&&a==x)))disagree[s]++;
   if(x==a&&y==b)same[s]++;
   pairs[s]++;
   const uint64_t c=m&-m,r=m+c;m=(((r^m)>>2)>>__builtin_ctzll(c))|r;
  }
 }
 for(int s:std::array<int,3>{2,23,44})printf("%d %llu %llu %llu\n",s,pairs[s],same[s],disagree[s]);
}

```
