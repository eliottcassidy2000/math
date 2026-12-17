# Hamiltonian paths distinguish every interleaved metric fiber at order 27

The [simple-cycle census](https://github.com/eliottcassidy2000/math/blob/d6fd9244f1cef6dcc0c915c898a57154e9a4a78d/research/circulant-27-interleaved-metric-fibers-simple-cycle-separation.md) leaves open whether Hamiltonian-path counts distinguish these charts. **They distinguish the two converse pairs inside all 54 interleaved four-chart fibers** with shell partition {1,3}|{2}. In contrast, [consecutive-block fibers](https://github.com/eliottcassidy2000/math/blob/9f0b2669ec121ded57bf2e77cc6dd4ccc772f732/research/circulant-packet-metric-fiber-hamiltonian-run-bijection.md) have a path bijection. Thus the full labelled simplex metric, even for cyclic tournaments at a fixed odd order, does not in general determine the Chan–Pak counting statistic. This does not address all path-count attainability.

As in the cycle census, the 54 fibres fall in six unit-multiplication orbits of nine fibers. Reversing all arcs preserves Hamiltonian-path counts by reversing each path. Hence it suffices to test the two masks indicated in each row (mask bit i−1 chooses displacement i for i=1,…,13; the other mask flips the middle valuation shell):

| Mask | Flipped | Hamiltonian paths | Flipped Hamiltonian paths | Absolute difference |
|---:|---:|---:|---:|---:|
| 34 | 2054 | 417644659117900492821 | 417588798754445014413 | 55860363455478408 |
| 41 | 2061 | 417436046319257390025 | 417514459531300482591 | 78413212043092566 |
| 107 | 2127 | 417666435751711963215 | 417678209712049002741 | 11773960337039526 |
| 163 | 2183 | 417770942005134657315 | 417840343325737172325 | 69401320602515010 |
| 187 | 2207 | 417434138412644267091 | 417471164843819606973 | 37026431175339882 |
| 419 | 2439 | 417707213849608162527 | 417750250214506446441 | 43036364898283914 |

The count is divisible by 27 by translation. On dividing by 27, the difference has 2-adic valuation 3 in the first row and 1 in the other five. Thus mod 4 of the rooted count separates 45 fibers, while mod 16 separates all 54. Both minimum exponents follow directly from the integer counts.

## Exact centered-path fold

Write A(M) for the number of directed paths on M ∪ {0}, ending at 0, where M is a subset of the nonzero residues. The path may begin anywhere in that set. Then A(empty)=1 and
```
A(M) = sum over x in M with x→0 of A((M−x) without 0).
```
Indeed x is the penultimate vertex, and translation by −x re-centers its prefix. This needs one entry per subset rather than a separate last-vertex slot.

Pin the middle vertex, the fourteenth in the ordered path, at 0. Split the 26 remaining vertices into the ordered prefix set M of size 13 and suffix set M^c. Negation is an anti-isomorphism of a cyclic tournament; reverse and negate the suffix to count it as a path ending at zero on −M^c. The total over all middle vertices is therefore
```
27 · sum_(|M|=13) A(M) A(−M^c).
```
Products of the prefix and suffix use disjoint outer vertex sets and so impose exactly the required noncollision condition.

Only subsets of size at most 13 enter the main computation. On s vertices before a fixed endpoint, permute within each of floor(s/2) disjoint consecutive pairs. At most one orientation of those pairs can appear in a valid path, so A(M)≤s!/2^floor(s/2). The bound fits the 32-bit array even at s=14; each product is accumulated in a 128-bit integer, which also exceeds the trivial 27! bound. This is an exact computation, not an estimate or modular inference.

The replay checks direct brute-force paths in every cyclic mask at orders 3, 5, 7 and 9. An additional 12+14 split around the thirteenth vertex gives the same integers on both masks in rows 34, 107 and 419. To repeat that check set l=e/2−1 for n=27, replace the DP depth h by e−l, and use l rather than h for the final subset loop.

## Native replay

Compile the following as C++20 with optimization, for example g++ -O3 -std=c++20 replay.cpp -o replay. The main table uses 256 MiB of numeric storage.

```cpp
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
using U=uint32_t; using Wide=unsigned __int128;
std::string dec(Wide x){std::string s;do{s+=char('0'+x%10);x/=10;}while(x); std::reverse(s.begin(),s.end());return s;}
U next(U z){const U b=z&-z,h=z+b;return h+((h^z)>>(2+__builtin_ctz(b)));}
U rev(U x){
 x=((x>>1)&0x55555555u)|((x&0x55555555u)<<1);
 x=((x>>2)&0x33333333u)|((x&0x33333333u)<<2);
 x=((x>>4)&0x0f0f0f0fu)|((x&0x0f0f0f0fu)<<4);
 return __builtin_bswap32(x);
}
bool arc(int n,U m,int d){int k=std::min(d,n-d);bool b=(m>>(k-1))&1;return (k==d)==b;}
Wide exact(int n,U m,std::vector<U>&dp){
 const int e=n-1,h=e/2;const U size=1u<<e,mask=(1u<<n)-1;
 U in=0; for(int x=1;x<n;x++)if(arc(n,m,n-x))in|=1u<<x;
 dp[0]=1;
 for(int k=1;k<=h;k++)for(U z=(1u<<k)-1;z<size;z=next(z)){
  const U v=z<<1;uint64_t total=0;
  for(U c=v&in;c;c&=c-1){
   const int x=__builtin_ctz(c);
   const U pred=(((v>>x)|(v<<(n-x)))&mask)>>1;
   total+=dp[pred];
  }
  assert(total<=UINT32_MAX);dp[z]=U(total);
 }
 Wide total=0;
 for(U z=(1u<<h)-1;z<size;z=next(z)){
  const U w=rev((size-1)^z)>>(32-e);
  total+=uint64_t(dp[z])*dp[w];
 }
 return total*n;
}
uint64_t brute(int n,U m,int x,U left){
 if(!left)return 1;
 uint64_t a=0;
 for(U c=left;c;c&=c-1){const int y=__builtin_ctz(c);if(arc(n,m,(n+y-x)%n))a+=brute(n,m,y,left^(1u<<y));}
 return a;
}
U flip(U m){for(int i=1;i<=13;i++)if(i%3==0&&i%9!=0)m^=1u<<(i-1);return m;}
int main(){
 std::vector<U> dp(1u<<26);
 for(int n:{3,5,7,9})for(U m=0;m<1u<<((n-1)/2);m++)
  assert(exact(n,m,dp)==Wide(n)*brute(n,m,0,(1u<<n)-2));
 for(U m:{34,41,107,163,187,419}){
   const auto a=exact(27,m,dp),b=exact(27,flip(m),dp);
   std::cout<<m<<" "<<flip(m)<<" "<<dec(a)<<" "<<dec(b)<<" "<<dec(a>b?a-b:b-a)<<std::endl;
 }
}
```
