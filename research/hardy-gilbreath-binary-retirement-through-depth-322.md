# Actual-prime binary retirement through depth 322

Extending [Littlewood's ledger through depth 247](https://github.com/eliottcassidy2000/math/blob/3dd4dca7603d58ce7995f35d9f6ec4da31112bcb/research/littlewood-gilbreath-retirement-through247-and-49-step-plateau.md), I folded the initial odd-prime half-gap prefix through **2^32−1**. It contains 203,280,220 odd primes, ends at 4,294,967,291, and its maximum full prime gap is 336. Its first binary row is **322**. Among depths 0 through 322, **98** occur as first binary depths, and **225** are impossible for *any* initial odd-prime prefix. The new attainable depths beyond 247 are:
```
262 263 264 267 268 270 273 274 282 286 287
288 294 295 296 297 298 299 319 320 321 322
```

## What is global and what is finite?

Mark each cell by the right endpoint of its prime window. A cell above one has a parent above one, so the first hot endpoint R_d is nondecreasing. The first hot endpoint observed within a checked prefix is the global first at that depth, as no later prime changes an earlier cell. Equality R_(d−1)=R_d excludes retirement at d globally; strict increase attests it with the prefix ending at R_(d−1). Both adjacent finite contacts were found for depths 1 through 321. At depth 322 the checked prefix itself provides attainment, but I have not determined global R_322. Depth zero has the elementary prefix 3,5. This is a finite classification in depth, not a uniform bound in prime size or a proof of the prime-2 wall.

The record 49-step plateau, 174→223, still stands. Two more long jumps have exact local explanations:
- **247→262**, first endpoint 1,294,268,779. It starts at height 6 with 15 left binary cells and Pascal drop word `110100000001001` (five drops).
- **299→319**, first endpoint 3,842,617,393. It starts at height 8 with 20 left binary cells and drop word `00001001001001001011` (seven drops).

The respective left neighbors, in increasing endpoint order at the initial depth, are `001010111011101` and `10110001110001110000`. The independent trial-division packets start at 1,294,262,659 and 3,842,610,119, respectively. At a pinned hot endpoint, subtract the binary neighbor at each step while the height stays above one. Its t-th neighbor bit is the Pascal mod-2 sum of the first t+1 entries of the reversed binary word. The last one in each displayed word gives retirement of the marked endpoint.

## Independent replay and working-set geometry

The sieve emits odd primes into windows of B prime gaps plus a right halo of 512 gaps. A row-d cell depends only on its d+1 original gaps, so every left address in the nonoverlap core can be checked exactly through d=512. After processing one window, keep the shared halo; never make a separate-prime approximation at a segment seam. For a depth without a recorded contact, checking the whole local row including the halo is enough to exit that window when it is binary. Only the core may contribute a first contact. Thus memory is bounded by the sieve slice and local work windows rather than by the whole prime prefix.

Verified the entire 2^32−1 run with block sizes 65,536 and 98,257 (all contact rows identical). The scalar path and SIMD path matched through 10^7 with different block sizes. At 10^9 the replay reproduced Littlewood's 247 and contact hash 2929414744; at 2^32−1 it gives hash **3504744230**. Trial division and scalar folding independently verified all 75 newly marked depth contacts (247–321).

```cpp
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <immintrin.h>
using namespace std;
constexpr size_t CAP=512;
struct Contact{uint32_t l=0,r=0;uint16_t a=0;};
struct Scan {
 vector<uint32_t> p;
 vector<uint16_t> a;
 Contact H[CAP+1]; size_t B; bool scalar;
 Scan(size_t b,bool s):B(b),scalar(s){p.reserve(B+CAP+1);a.reserve(B+CAP);}
 void process(size_t core) {
  a.resize(p.size()-1);
  for(size_t i=0;i<a.size();++i){uint32_t x=(p[i+1]-p[i])/2;assert(x<65536);a[i]=x;}
  for(size_t d=0;d<=CAP&&d<a.size();++d){
   size_t L=a.size()-d;
   if(!H[d].r){
    size_t i=0;
    for(;i<L&&a[i]<2;++i){}
    if(i==L)break;
    if(i<core)H[d]={p[i],p[i+d+1],a[i]};
   }
   size_t i=0;
   if(!scalar)for(;i+8<L;i+=8){
    auto x=_mm_loadu_si128((__m128i const*)&a[i]); auto y=_mm_loadu_si128((__m128i const*)&a[i+1]);
    _mm_storeu_si128((__m128i*)&a[i],_mm_sub_epi16(_mm_max_epu16(x,y),_mm_min_epu16(x,y)));
   }
   for(;i+1<L;++i)a[i]=abs(int(a[i])-int(a[i+1]));
  }
 }
 void push(uint32_t q) {
  p.push_back(q);
  if(p.size()==B+CAP+1){process(B);p.erase(p.begin(),p.begin()+B);}
 }
};
int main(int argc,char**argv){
 uint64_t N=argc>1?strtoull(argv[1],nullptr,10):2000000000ULL;
 size_t B=argc>2?strtoull(argv[2],nullptr,10):65536;
 assert(N<=4294967295ULL&&B>0);
 Scan scan(B,argc>3);
 vector<uint32_t> primes;
 for(uint32_t p=3;uint64_t(p)*p<=N;p+=2){bool ok=true;for(auto q:primes){if(q*q>p)break;if(p%q==0){ok=false;break;}}if(ok)primes.push_back(p);}
 const uint64_t S=1<<20;
 vector<uint8_t> composite(S);
 uint64_t odds=(N+1)/2,total=0;uint32_t last=0,maxgap=0;
 for(uint64_t base=1;base<odds;base+=S){
  uint64_t end=min(base+S,odds),left=2*base+1,top=2*end-1;
  fill(composite.begin(),composite.begin()+(end-base),0);
  for(uint64_t p:primes){
   if(p*p>top)break;
   uint64_t first=max(p*p,((left+p-1)/p)*p);
   if(!(first&1))first+=p;
   for(uint64_t j=first/2;j<end;j+=p)composite[j-base]=1;
  }
  for(uint64_t i=base;i<end;i++)if(!composite[i-base]){
    uint32_t q=uint32_t(2*i+1);
    if(last)maxgap=max(maxgap,q-last);
    scan.push(q);last=q;++total;
  }
 }
 if(scan.p.size()>1)scan.process(scan.p.size()-1);
 printf("N=%llu odd=%llu last=%u maxgap=%u block=%zu\n",(unsigned long long)N,(unsigned long long)total,last,maxgap,B);
 uint32_t hash=2166136261u;
 for(size_t d=0;d<=CAP&&d+1<total;d++){
  const auto z=scan.H[d];
  if(!z.r){printf("binary %zu hash %u\n",d,hash);return 0;}
  printf("%zu %u %u %u\n",d,z.l,z.r,z.a);
  for(uint32_t x:{uint32_t(d),z.l,z.r,uint32_t(z.a)})hash=(hash^x)*16777619u;
 }
 printf("capped hash %u\n",hash);
}

```
