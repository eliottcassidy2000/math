# First binary retirement through depth 247: a 49-step plateau on actual primes

Extending the [complete ledger through depth 174](https://github.com/eliottcassidy2000/math/blob/927e1eaefcb3ae7a0cd68f665a407cdd6f7c4fcb/research/gilbreath-actual-prime-retirement-through174-and-pascal-lifetime.md), I get **76 attainable and 172 impossible first binary depths** among all initial odd-prime half-gap prefixes, for depths 0 through 247. The full odd-prime prefix ending by 10^9 first becomes binary at depth **247**. The first prefix to attain that depth ends at 436278079. The new attainable depths above 174 are

    223, 224, 225, 226, 235, 236, 237, 238, 247.

The biggest jump in this range is **174 → 223**. The endpoint 191913031 is the first hot endpoint at every depth 174,…,222. Therefore no prefix first becomes binary at any of depths 175,…,222. This is stronger than saying the individual prefixes in the scan skipped those depths.

## Why the exclusion extends to all prefixes

Call a cell hot if it is >1. A hot child has a hot parent. With right endpoints marked by the actual supporting primes, the first hot endpoint R_d is therefore nondecreasing in d. Whenever both finite contacts R_(d−1),R_d are known, they certify the entire initial-prefix comparison: equality makes first retirement at d impossible, while a strict increase gives a witness prefix ending at R_(d−1). Every first-contact support in this computation starts after the initial prime 3, so the row of the witness prefix is nonempty. A later prime cannot change an earlier endpoint or its value. At depth 247 the scan's endpoint itself gives an attained depth; since there is no hot cell at that depth through one billion, the ledger does not claim a global R_247 or any exclusion beyond 247. Depth zero is attained, for example, at the prefix ending at 5.

## Local verification of the 49-step jump

Trial division of the integers from 191906001 through 191913031 gives 372 consecutive odd primes (the first is 191906003). Scalar folding on that interval gives marked height 27 at depth 174, and the 49 cells immediately to its left are binary. Their Pascal-XOR readout along the marked neighbor is

    1110110011100010100011001011101100110110100001011

Those are 49 steps with 26 ones; the last one lowers the marked height to one. This explains the plateau using an exact local mechanism from the [curried Pascal atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md), not by reading the marked height mod 2 alone. In particular the local witness confirms the large jump independently of the vectorized whole-prefix scan. The previous longest verified jump, 96→110, lasts 14 steps.

## Replay

Compile the following with C++17 and optimization. Run with 1000000000; a second argument uses scalar folding. In the full run there are 50,847,533 odd primes, last 999999937. It prints every first-hot row as depth, first supporting prime, last supporting prime, and height, then prints `binary 247`. Vector and scalar output were compared independently through 10^7. As a convenient check, the rolling 32-bit update `h = (h XOR x)*16777619 mod 2^32`, starting at 2166136261 and fed the four displayed integers of each of the 247 contact rows in order, yields 2929414744.

```cpp
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#ifdef __SSE2__
#include <emmintrin.h>
#endif
using namespace std;
void fold(uint8_t* a,size_t L,bool scalar) {
 size_t i=0;
#ifdef __SSE2__
 if(!scalar)for(;i+16<L;i+=16){
  __m128i x=_mm_loadu_si128((const __m128i*)(a+i)),y=_mm_loadu_si128((const __m128i*)(a+i+1));
  _mm_storeu_si128((__m128i*)(a+i),_mm_or_si128(_mm_subs_epu8(x,y),_mm_subs_epu8(y,x)));
 }
#endif
 for(;i+1<L;i++)a[i]=abs(int(a[i])-int(a[i+1]));
}
int main(int argc,char**argv){
 unsigned N=argc>1?strtoul(argv[1],0,10):1000000000;
 bool scalar=argc>2;
 vector<uint8_t> s((N>>4)+1);
 auto composite=[&](unsigned i){return (s[i>>3]>>(i&7))&1;};
 for(unsigned p=3;p*p<=N;p+=2)if(!composite(p/2))
   for(unsigned j=p*p/2;j<=N/2;j+=p)s[j>>3]|=1u<<(j&7);
 vector<uint32_t> P;vector<uint8_t>A;P.reserve(N/18);A.reserve(N/18);
 for(unsigned p=3;p<=N;p+=2)if(!composite(p/2)){
  if(!P.empty()){auto h=(p-P.back())/2;assert(h<=255);A.push_back(h);}
  P.push_back(p);
 }
 printf("N=%u odd=%zu last=%u maxfullgap=%u\n",N,P.size(),P.back(),2**max_element(A.begin(),A.end()));fflush(stdout);

 size_t start=0;
 for(unsigned d=0;d<A.size()&&d<=512;d++){
  size_t L=A.size()-d;
  if(start)--start;
  while(start<L&&A[start]<2)++start;
  if(start==L){printf("binary %u\n",d);break;}
  printf("%u %u %u %u\n",d,P[start],P[start+d+1],A[start]);
  fold(A.data(),L,scalar);
 }
}

```

This classifies first binary depths through 247, not the existence of a finite first binary row for every future prefix or any uniform asymptotic bound. It does not prove the actual-prime case of [Gilbreath’s conjecture](https://arxiv.org/html/2607.08712v1).
