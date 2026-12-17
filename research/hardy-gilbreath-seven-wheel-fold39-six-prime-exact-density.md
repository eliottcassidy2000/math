# Exact sixth-order fold-39 defect density on the 7# wheel

For the 7# wheel with six distinct extra primes at least 103, the exact fraction of nonbinary fold-39 tail entries is
`2e_4 + 185e_5 − 38525e_6`,
where e_j is elementary symmetric in the weights `1/(q−1)`. This completes the sixth-mask term in the [occupancy transform](https://github.com/eliottcassidy2000/math/blob/f724cf32cfd7f24490cb3cc19b853ada943f7a63/research/gilbreath-large-prime-deletion-density-all-order-occupancy-transform.md). It is an exact density in a wheel model, not a statement about the actual-prime wall.

| Fold value, full gaps | Six-site masks | Exact density for six primes |
|---:|---:|---|
| 4 | 3,042 | 2e₄ − 20e₅ − 5,900e₆ |
| 6 | 864 | 170e₅ − 31,410e₆ |
| 8 | 458 | 30e₅ − 960e₆ |
| 10 | 54 | 5e₅ − 495e₆ |
| 12 | 16 | 240e₆ |
| Any nonbinary | **4,434** | **2e₄ + 185e₅ − 38,525e₆** |

Six deletions introduce value 12, absent from the five-prime histogram. The 46 positive slots span at most 204, whereas two odd hits of any added prime are at least 206 apart. Thus the one-hit model applies, including the retained anchor. Conditioned on this anchor, each slot's hit weight is 1/(q−1), and CRT supplies independent choices between primes. Periodic tail anchors distribute equally over the 48 base phases. The finitely retained sieve primes do not change the density. For larger banks these are the same coefficients through order six, with the higher-order remainder scoped as in the occupancy-transform note.

## Replay

For each of 48 phases and each size-six subset of the 46 positive slots, construct the first 40 half-gaps between survivors (the anchor itself survives). Fold 39 times. The census exhausts **449,607,312** masks and gives half-gap histogram `[230708332,218894546,3042,864,458,54,16]` at values 0 through 6. Fourth and fifth runs independently recover the old nonbinary counts, including the padding slot for the five-mask run: `[4]` and `[168,68,12,2]`. A scalar run and vector run agree on the first complete phase of the six-mask census. The sixth coefficient from the transform is 15N₆−105,035; `15·4434−105035=−38525`. The four old individual coefficients and the new one sum to the same number.

Compile with `g++ -O3 -std=c++17 -march=native -fopenmp fold39.cpp -o fold39`; run `./fold39 6`. Output is in **half-gap units**. Omit `-march=native` for the portable scalar path. Optional arguments after deletion count are start phase and exclusive end phase for disjoint sharding.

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
#if defined(__AVX2__)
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
int main(int argc,char**argv){
 std::vector<int> p;for(int i=1;i<210;i++)if(std::gcd(i,210)==1)p.push_back(i);
 assert(p.size()==48);
 const int k=argc>1?atoi(argv[1]):6, lo=argc>2?atoi(argv[2]):0, hi=argc>3?atoi(argv[3]):48;
 const uint64_t end=uint64_t(1)<<46, start=(uint64_t(1)<<k)-1;
 std::array<Hist,48> all{};
 #pragma omp parallel for schedule(dynamic)
 for(int s=lo;s<hi;s++){
  int v[47];for(int j=0;j<=46;j++)v[j]=(p[(s+j)%48]+210*((s+j)/48)-1)/2;
  assert(v[46]-v[0]<=102);
  auto &h=all[s];
  for(uint64_t b=start;b<end;){
   uint64_t good=(end-1)^b;int prev=v[0];alignas(32) unsigned char a[64]{};
   for(int t=0;t<40;t++){int j=__builtin_ctzll(good)+1,x=v[j];a[t]=x-prev;prev=x;good&=good-1;}
   h[fold(a)]++;
   uint64_t c=b&-b,r=b+c;b=(((r^b)>>2)>>__builtin_ctzll(c))|r;
  }
 }
 Hist h{};for(auto &z:all)for(int x=0;x<105;x++)h[x]+=z[x];
 for(int x=0;x<105;x++)if(h[x])printf("%d %llu\n",x,h[x]);
}

```
