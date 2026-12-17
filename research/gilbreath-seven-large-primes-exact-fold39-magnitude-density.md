# Exact fold-39 magnitude density with seven added primes on 7#

For seven distinct added primes at least **103**, the density of nonbinary full-gap values at fold 39 in the 7# wheel tail is
```
2e4 + 185e5 − 38525e6 + 3285310e7,
```
where the e_j are elementary symmetric in 1/(q−1), conditional on the anchor surviving. This is an exact wheel result, not the actual-prime wall.

| Full-gap value | Exact seven-site mask count | Coefficient of e7 |
|---:|---:|---:|
| 4 | 33,036 | 142,100 |
| 6 | 9,118 | 3,722,530 |
| 8 | 3,312 | −575,820 |
| 10 | 816 | 34,930 |
| 12 | 270 | −45,570 |
| 14 | 68 | 7,140 |
| **Any nonbinary** | **46,620** | **3,285,310** |

The lower-order coefficients are those of the [six-prime census](https://github.com/eliottcassidy2000/math/blob/2c6e1b075db184c86833cc259569ef48027d0c8b/research/hardy-gilbreath-seven-wheel-fold39-six-prime-exact-density.md) and the seventh-order correction is from the [occupancy transform and parity shadow](https://github.com/eliottcassidy2000/math/blob/c5a5d61e44cbf8e2e89fed146b609eb19a57540c/research/gilbreath-seven-prime-fold39-exact-parity-and-occupancy-offset.md). In particular 105·46620−1609790=3285310. Value 14 is new at this order.

## Why 103 is enough even though the span is 208

All residues in the first 47 positive slots are distinct modulo 103 in the half-distance chart. Check the 48 old-wheel phases. The only repeated residue when including the retained anchor is the anchor's own class at positive slot 47, in 15 phases. Removing this impossible hit from the formal one-hit law does not affect the output: if prime 103 chooses slot 47, the other six primes can delete at most six of the first 46 slots, so 40 survivors still precede that slot. Primes at least 107 have no possible duplicate in this window. Thus the standard transform still computes the answer with 103 present. This argument does not cover 101, which can repeat in earlier slots.

## Enumeration and independent checksum

Group a mask by the last survivor index n=40+d, where d is the number of deleted slots before it. Enumerate d deletions among slots 1 through n−1 and multiply by the number of ways to place the remaining 7−d deletions after n. Reflection of that window reverses the gap word and preserves every apex. The base wheel reflection sends phase s to 47−s−n modulo 48, so scan the smaller phase with weight two and the fixed phase with weight one. This reduces the main census to 1,564,018,184 folds instead of 3,018,791,952 full masks. Whenever a fold row has become binary, its final value equals the independently computed Rule-90 parity.

The complete histogram in half-gap units (including 0 and 1) is:
```
0 1464469486
1 1554275846
2 33036
3 9118
4 3312
5 816
6 270
7 68
```
The even and odd sums agree with the separate parity DP. Running at k=6 reproduces the full older census.

Compile with `g++ -O3 -mavx2 -mbmi -fopenmp fold39.cpp -o fold39`; run `./fold39 7` or `./fold39 6`. The optional old phase range selects representatives, including their reflection weight, for disjoint sharding.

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
int main(int argc,char**argv){
  int k=argc>1?atoi(argv[1]):7;
  int lo=argc>2?atoi(argv[2]):0,hi=argc>3?atoi(argv[3]):48;
  unsigned L=40+k;
  for(int n=0;n<=32;n++)for(int j=0;j<n;j++)masks[n][j]=254;
  std::vector<int> p;for(int i=1;i<210;i++)if(std::gcd(i,210)==1)p.push_back(i);
  std::array<Hist,48> all{};
  #pragma omp parallel for schedule(dynamic)
  for(int s=lo;s<hi;s++){
    int v[48];for(unsigned j=0;j<=L;j++)v[j]=(p[(s+j)%48]+210*((s+j)/48)-1)/2;
    auto& h=all[s];
    for(int d=0;d<=k;d++){
      const int n=40+d,s2=(95-s-n)%48;
      if(s>s2)continue;
      const Q wt=C(L-n,k-d)*(s==s2?1:2);
      const Q end=Q(1)<<(n-1);
      for(Q b=(Q(1)<<d)-1;b<end;){
        const Q good=(end-1)^b;
        Q g=good;int prev=v[0],par=prev;alignas(32) unsigned char a[64]{};
        for(int j=0;j<39;j++){
          int h=__builtin_ctzll(g)+1,x=v[h];
          a[j]=x-prev;prev=x;g&=g-1;
          if(j==7||j==31)par^=x;
        }
        a[39]=v[n]-prev;par=(par^v[n])&1;
        int f=fold(a,par);assert((f&1)==par);h[f]+=wt;
        if(!d)break;
        const Q c=b&-b,r=b+c;b=(((r^b)>>2)>>__builtin_ctzll(c))|r;
      }
    }
    fprintf(stderr,"phase %d complete\n",s);
  }
  Hist H{};for(auto &h:all)for(int i=0;i<106;i++)H[i]+=h[i];
  if(lo==0&&hi==48)assert(std::accumulate(H.begin(),H.end(),Q(0))==48*C(L,k));
  for(int i=0;i<106;i++)if(H[i])printf("%d %llu\n",i,(unsigned long long)H[i]);
}

~~~
