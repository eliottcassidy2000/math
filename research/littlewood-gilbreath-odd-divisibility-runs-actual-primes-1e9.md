# Exact odd-divisibility runs after integer folding through one billion

The [100-million integer replay](https://github.com/eliottcassidy2000/math/blob/673303b728b53b88756e4eb3428d8b5ae7d7748f/research/littlewood-gilbreath-odd-divisibility-runs-actual-primes-1e8.md) now extends to **all 50,847,533 consecutive odd primes through 10^9**, with no gap cap. At the marked depths I distinguish unrestricted divisibility (zero allowed), runs containing a nonzero multiple, and runs entirely of positive multiples.

| Depth | Max cell | Longest zero run | Longest odd-prime divisible run with a positive entry | Longest entirely positive odd-prime divisible run |
|---:|---:|---:|:---|---:|
| 39 | 106 | 25 | 22 (mod 7) | 16 |
| 63 | 96 | 23 | 18 (mod 3) | 15 |
| 127 | 64 | 25 | 17 (mod 13) | 16 |
| 173 | 38 | 26 | 14 (mod 3) | 2 |
| 174 | 38 | 25 | 13 (mod 3) | 1 |

Depth 127's 25-even record from the [two-anchor parity census](https://github.com/eliottcassidy2000/math/blob/51af190cd81ffcb62a7d0910f55c461e1a6440d9/research/littlewood-gilbreath-dyadic-actual-prime-parity-run-census-1e9.md) is actually all zeros. It starts at 944489303 and its last supporting prime is 944492251. The strongest odd-prime run with a positive entry at that depth is **one zero followed by sixteen 13s** on support 464298727–464301349. This is a positive plateau, not a long zero tail with one nonzero. At depth 39 the 22 mod-7 cells on support 593766763–593768237 are instead seventeen zeros followed by five 14s. Depth 173's mod-3 witness starts with two sixes followed by twelve zeros. Independent trial division and scalar folding on those packets reproduce these patterns. At each of the five depths the unrestricted divisibility maximum for every odd prime equals the zero record, though the genuine maximum behaves quite differently with depth.

## Exact implementation

The optimized update uses unsigned byte saturation. For nonnegative bytes x,y, exactly one of the two directed saturated subtractions can be nonzero, so their bitwise OR is exactly |x−y| in each lane. The initial half-gaps are checked to fit in a byte (largest observed full gap 282), and differences cannot increase the maximum. Reading the overlapping vector one cell to the right is safe in a forward fold because every future read starts beyond all writes already completed. The last partial packet uses scalar differences. Scalar and vector output agreed byte for byte through 10^7, and local record packets were independently checked.

Save the source as C++17, compile with optimization, run with argument 1000000000. A second argument forces the scalar path. Each modulus row prints unrestricted / with a positive entry / entirely positive in that order, with length, tie count, earliest supporting prime endpoints, and number of positive entries.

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
struct Record{size_t len=0,start=0,k=0,pop=0;
 void test(size_t l,size_t i,size_t t){if(l>len){len=l;start=i;k=0;pop=t;}if(l==len&&l)++k;}
};
bool prime(unsigned q){if(q<2)return false;for(unsigned p=2;p*p<=q;p++)if(!(q%p))return false;return true;}
void scan(const vector<uint32_t>&p,const vector<uint8_t>&a,size_t L,unsigned d){
 unsigned H=*max_element(a.begin(),a.begin()+L);printf("depth=%u H=%u L=%zu\n",d,H,L);
 for(unsigned q=0;q<=max(3u,H);q++)if(!q||prime(q)){
 Record all,mixed,positive;size_t begin=0,t=0,cur=0;
 for(size_t i=0;i<=L;i++){
   unsigned x=i==L?256:a[i];bool good=i<L&&(q?x%q==0:x==0);
   if(good){if(x){t++;cur++;}else{positive.test(cur,i-cur,cur);cur=0;}}
   else{
    all.test(i-begin,begin,t);if(t)mixed.test(i-begin,begin,t);
    positive.test(cur,i-cur,cur);begin=i+1;t=cur=0;
   }
 }
 printf("q=%u",q);for(auto z:{all,mixed,positive}){
  printf(" %zu:%zu",z.len,z.k);if(z.len)printf(":%u-%u:%zu",p[z.start],p[z.start+z.len+d],z.pop);
 }puts("");
 }
 fflush(stdout);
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
 for(unsigned d=0;d<=174;d++){
   size_t L=A.size()-d;if(d==39||d==63||d==127||d==173||d==174)scan(P,A,L,d);
   if(d<174)fold(A.data(),L,scalar);
 }
}

```

Selected independently replayed words are:
```
464298727 | 464301349 | 127 | 0,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13
593766763 | 593768237 | 39 | 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,14,14,14,14,14
709205177 | 709208911 | 173 | 6,6,0,0,0,0,0,0,0,0,0,0,0,0
871759129 | 871763363 | 173 | 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0
```

No uniform bound in height or depth follows. At depth 174 the row is not binary through 10^9 (its maximum is 38), even though the smaller 10^8 prefix had already cooled there. This is not yet a bound of the kind needed for the [deterministic Gilbreath reduction](https://arxiv.org/html/2607.08712v1#S1.SS4).
