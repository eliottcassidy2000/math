# Prime 101 changes the seventh-order fold-39 magnitude coefficient by −31,875

The [seventh-order wheel census](https://github.com/eliottcassidy2000/math/blob/1744cc46676ab9ebcb8bfe1df2e4de9dc15d5824/research/gilbreath-seven-large-primes-exact-fold39-magnitude-density.md) has 46,620 bad masks and coefficient 3,285,310 at e₇. An independent vector run here reproduced the counts for full-gap values 4 through 14: 33,036 / 9,118 / 3,312 / 816 / 270 / 68, over 3,018,791,952 masks. A separate scalar kernel agreed on 2,400,000 sampled phase/mask pairs.

Allow **101 and six other added primes all ≥107**, and let w=1/100 with e_j^* taken over those six other primes, using weights 1/(q−1). Relative to the old seven-prime magnitude polynomial evaluated at the same weights, the exact correction to nonbinary density is
`+125 w e_5^* − 31875 w e_6^*`.
Thus its seventh-order coefficient on this bank is **3,253,435**. The +125 reproduces the [sixth-order 101 correction](https://github.com/eliottcassidy2000/math/blob/a60db15ed9e269e41cc9e8297bb23394ea3fe703/research/gilbreath-six-large-primes-exact-fold39-density-and-101-correction.md). It is important that the other six are at least 107: this proof does **not** cover a bank containing both 101 and 103. The [103-only anchor alias](https://github.com/eliottcassidy2000/math/blob/a10aec9f75b558370bb469362b06537ee2502f17/research/ramanujan-gilbreath-seven-prime-103-anchor-alias-is-inert.md) is inert on its own, not automatically inert in that mixed bank.

| Full-gap value | Coefficient of w e₅* | Coefficient of w e₆* |
|---:|---:|---:|
|4|150|−39,360|
|6|−25|7,605|
|8|0|−720|
|10|0|510|
|12|0|90|
|14|0|0|

## Short correction computation

Condition on the anchor surviving. In the 47 positive-slot board let D_j set deletion bit j; the operators commute and are idempotent. Write U=Σ(D_j−1). Each prime ≥107 contributes 1+w_q U by distinctness of its slot residues. The difference between the actual prime-101 operator and 1+wU is w times the sum of the following corrections for its alias pairs (i,j), with i<j:
- For two eligible slots use (D_i−1)(D_j−1).
- For i=0, the retained anchor, use −(D_j−1).

These are differences of operators on the same physical mask, not independent tests of separate gaps. Positive-slot aliases have i=1 or 2 and j=46 or 47; anchor aliases have j=45, 46 or 47. A mixed evaluation can need old slot 48: a double hit at 101 plus six distinct other hits leave only 39 survivors among the first 47. Slot 48 then **necessarily survives** because all seven prime marks are already assigned. All other cases already have 40 survivors within the first 47. In particular a prime-101 collision involving slot 48 cannot change the output if that is the 101 hit: it removes at most one old site earlier than 48. This justifies using the projection to 47 slots for all the operators, with old slot 48 available as a backup in the output evaluator.

For each size-k distinct mask S, sum the signed change over all 48 phases and alias pairs. If S already contains a slot in the difference operator the contribution vanishes. If fewer than j−40 earlier sites can be deleted, j is beyond rank 40 and its discrete difference vanishes. This leaves only k=5 and k=6:

| k | value 4 | value 6 | value 8 | value 10 | value 12 |
|---:|---:|---:|---:|---:|---:|
|5|60|−10|0|0|0|
|6|46|62|−48|34|6|

Use the [occupancy transform](https://github.com/eliottcassidy2000/math/blob/f724cf32cfd7f24490cb3cc19b853ada943f7a63/research/gilbreath-large-prime-deletion-density-all-order-occupancy-transform.md) for U^m. At m=5 the weight of each size-five mask is 5!. At m=6 the weights of size-five and size-six masks are respectively 5!(15−6·47)=−32,040 and 6!=720. Divide the phase sum by 48 to obtain the displayed coefficients. All calculations are for the periodic sieve model, not for the leading 1 on actual consecutive primes.

## Replay

Compile with `g++ -O3 -march=native -fopenmp -std=c++17 g39.cpp -o g39` (requires BMI2 for the compact-mask deposit; the folding kernel uses AVX512BW when available). Output table uses half-gap units. For finite-sieve context compare [Granville, §2](https://arxiv.org/html/2607.04166v3#S2).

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
   if(n==20||n==12||n==6){
    auto m=_mm512_cmpgt_epu8_mask(z,_mm512_set1_epi8(1))&((uint64_t(1)<<(n-1))-1);
    if(!m) return 0; // parity computed independently
   }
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
 uint64_t good=((uint64_t(1)<<48)-1)^d;int prev=v[0];alignas(32) unsigned char row[65]{};
 for(int k=0;k<40;k++){int j=__builtin_ctzll(good)+1,x=v[j];row[k]=x-prev;prev=x;good&=good-1;}
 return fold(row);
}
using HS=std::array<long long,20>;
int main(){
 std::vector<int> p;for(int i=1;i<210;i++)if(std::gcd(i,210)==1)p.push_back(i);
 std::array<std::array<HS,7>,48> all{};
 #pragma omp parallel for schedule(dynamic)
 for(int s=0;s<48;s++){
  int v[49];for(int j=0;j<=48;j++)v[j]=(p[(s+j)%48]+210*((s+j)/48)-1)/2;
  auto &h=all[s];
  for(int i=0;i<48;i++)for(int j=i+1;j<48;j++)if(v[j]-v[i]==101){
   const uint64_t B=uint64_t(1)<<(j-1),A=i?(uint64_t(1)<<(i-1)):0,before=B-1;
   int minimum=j-40-(i!=0);
   for(int k=std::max(0,minimum);k<=6;k++){
    int idx[47],N=0;for(int z=1;z<=47;z++)if(z!=i&&z!=j)idx[N++]=z;
    uint64_t end=uint64_t(1)<<N;for(uint64_t m=(uint64_t(1)<<k)-1;m<end;){
     int cut=j-1-(i!=0);
     if(__builtin_popcountll(m&((uint64_t(1)<<cut)-1))>=minimum){
      // Expand the compact mask into 47 available slots; compiler uses BMI2 pdep.
      const uint64_t slots=((uint64_t(1)<<47)-1) & ~(A|B);
      const uint64_t w=_pdep_u64(m,slots);
      auto put=[&](uint64_t x,int delta){int z=read(v,x);if(z>=2)h[k][z]+=delta;};
      if(i){put(w|A|B,1);put(w|A,-1);put(w|B,-1);put(w,1);}
      else{put(w|B,-1);put(w,1);}
     }
     if(!m)break;uint64_t c=m&-m,r=m+c;m=(((r^m)>>2)>>__builtin_ctzll(c))|r;
    }
   }
  }
 }
 for(int k=0;k<=6;k++){HS z{};for(const auto& s:all)for(int j=0;j<20;j++)z[j]+=s[k][j];
 printf("%d",k);for(int j=2;j<20;j++)if(z[j])printf(" %d:%lld",j,z[j]);printf("\n");}
}

```
