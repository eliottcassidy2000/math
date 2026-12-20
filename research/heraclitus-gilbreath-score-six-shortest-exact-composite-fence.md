# The shortest score-six Gilbreath tape has an exact guard-prime cutoff

[Shannon’s shortest score-six tape](https://github.com/eliottcassidy2000/math/blob/7fa172d8327c9bf0a810c100544b773333ba45a5/research/shannon-gilbreath-score-six-shortest-tapes-and-prime-adjacency.md) uses the eleven offsets
```
0,14,32,56,84,114,144,146,176,182,200.
```
All the target labels are prime in three tested windows through 100 billion, but each such window has intervening primes. Shannon exhibited a simultaneous composite fence through prime 79. **The smallest possible largest guard prime for the forward tape is 71. With guards no larger than 71, all 19 odd primes are necessary.** This improves the exhibited progression modulus by the exact factor 73·79=5,767. It does not manufacture a prime occurrence.

## An exact fence

For odd starts, use the following residues of the start mod each odd guard, in the stated order:
```
p:  3  5  7 11 13 17 19 23 29 31 37 41 43 47 53 59 61 67 71
r:  2  2  2  6  2 14  2  6 25 21  8 31 13 45 26 15 19 61 52
```
Combined with parity, the progression is exactly
```
n ≡ 33392102252404814351483507  (mod 557940830126698960967415390).
```
For n>71, every unlisted integer strictly between n and n+200 is composite, while no listed target is divisible by a guard. Directly checking all offsets gives:
```javascript
const t=new Set([0,14,32,56,84,114,144,146,176,182,200]);
const p=[2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n,53n,59n,61n,67n,71n];
const n=33392102252404814351483507n,m=557940830126698960967415390n;
if(p.reduce((a,b)=>a*b,1n)!==m)throw Error("modulus");
for(let j=0;j<=200;j++)if(p.some(q=>(n+BigInt(j))%q===0n)===t.has(j))throw Error(j);
```
Reflection gives the same optimization and the reflected residue n↦−n−200. Every larger prime sees at most eleven target labels and imposes no obstruction to the associated tuple of linear forms. Dickson applied to the listed 11 forms along this progression would therefore produce a genuine consecutive-prime block; this is conditional.

## Exhaustive lower certificate

Odd offsets are handled by parity. For the 89 remaining even interlopers, each allowed residue at prime p covers one mask and excludes all eleven target offsets. A single prime contributes at most one mask. Branch on an uncovered offset having the fewest candidate primes and try each such prime's unique covering residue, deleting it from the available primes upon choice. For a budget k, the sum of the k largest individual mask sizes on the uncovered set is an admissible upper bound. The same argument works with any nonnegative weights on the uncovered sites. The supplied integer weights are only a speedup: every bound is compared exactly, and neither a solver optimum nor rounded feasibility is used in the proof of impossibility. The two exact runs give
```
W  budget  feasible  visited      upper-bound prunes
67 18      0         641842       514551
71 18      0         2982743      2440601
```
In particular cutoff 67 covers every smaller prime cutoff, and cutoff 71 with budget 18 excludes every smaller guard count under that cutoff. Budgets above 71 are not being optimized here. Compile with `c++ -O3 -std=c++17 -mpopcnt fence.cpp -o fence` and run `./fence 67 18` and `./fence 71 18`. The search source has no external optimizer dependency.
```cpp
int WTS[]={164,0,266,0,0,49,0,59,103,0,52,213,0,223,0,198,0,0,224,185,57,0,294,0,214,0,241,333,0,374,0,0,240,335,0,260,212,0,374,0,374,254,0,163,280,0,374,297,0,0,323,0,297,0,226,236,0,296,0,0,187,280,0,0,147,0,0,215,146,0,105,0,0,205,108,0,0,215,0,226,0,57,0,184,0,0,25,56,0,54};
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
using U=unsigned __int128;
int pop(U x){return __builtin_popcountll((uint64_t)x)+__builtin_popcountll((uint64_t)(x>>64));}
int bit(U x){auto y=(uint64_t)x;return y?__builtin_ctzll(y):64+__builtin_ctzll((uint64_t)(x>>64));}
static const int T[]={0,14,32,56,84,114,144,146,176,182,200};
std::vector<int> I,P;
std::vector<std::vector<std::pair<U,int>>> WG;
std::array<int,90> weights{};
std::vector<std::vector<U>> G;
std::vector<std::array<U,90>> hit;
std::array<uint32_t,90> permits{};
uint64_t visits=0,capcut=0;
bool dfs(U left,uint32_t p,int k){
 visits++;if(!left)return true;if(!k)return false;
 int demand=pop(left),bound=0;
 std::array<int,91> hist{};
 for(uint32_t v=p;v;v&=v-1){
  const int j=__builtin_ctz(v);int c=0;
  for(auto m:G[j]) c=std::max(c,pop(m&left));
  hist[c]++;
 }
 for(int i=90,b=k;i&&b;i--){int f=std::min(b,hist[i]);bound+=i*f;b-=f;}
 if(bound<demand){capcut++;return false;}
 if(demand>12){int need=0,bw=0;std::array<int,40> bs{};int bi=0;for(U l=left;l;l&=l-1)need+=weights[bit(l)];
 for(uint32_t v=p;v;v&=v-1){int j=__builtin_ctz(v),c=0;
 for(auto [m,total]:WG[j]){if(total<=c)break;int x=0;for(U u=m&left;u;u&=u-1)x+=weights[bit(u)];c=std::max(c,x);}
 bs[bi++]=c;}
 std::sort(bs.begin(),bs.begin()+bi,std::greater<int>());for(int l=0;l<std::min(bi,k);l++)bw+=bs[l];
 if(bw<need){capcut++;return false;}}
 uint32_t cand=0;int score=100,pos=-1;
 for(U l=left;l;l&=l-1){
  int i=bit(l);uint32_t q=p&permits[i];int v=__builtin_popcount(q);
  if(v<score){score=v;pos=i;cand=q;}
  if(v<=1)break;
 }
 if(!score)return false;
 std::vector<std::pair<int,int>> list;
 for(uint32_t t=cand;t;t&=t-1){int j=__builtin_ctz(t);list.push_back({-pop(hit[j][pos]&left),j});}
 std::sort(list.begin(),list.end());
 for(auto [c,j]:list)if(dfs(left&~hit[j][pos],p^(1u<<j),k-1))return true;
 return false;
}
int main(int argc,char **argv){
 int W=atoi(argv[1]),K=atoi(argv[2]);
 for(int i=2;i<200;i+=2)if(std::find(T,T+11,i)==T+11)I.push_back(i);
 for(int p=3;p<=W;p+=2){bool q=true;for(int d=3;d*d<=p;d+=2)if(p%d==0)q=false;if(q)P.push_back(p);}
 G.resize(P.size());hit.resize(P.size());
 for(int j=0;j<(int)P.size();j++){
  int p=P[j];
  for(int r=0;r<p;r++){
   if(std::any_of(T,T+11,[&](int x){return (x+r)%p==0;}))continue;
   U m=0;for(int i=0;i<(int)I.size();i++)if((I[i]+r)%p==0)m|=U(1)<<i;
   if(!m)continue;G[j].push_back(m);
   for(U l=m;l;l&=l-1){int i=bit(l);hit[j][i]=m;permits[i]|=1u<<j;}
  }
 }
 WG.resize(P.size());
 for(int i=0;i<(int)I.size();i++)weights[i]=WTS[i];
 for(int j=0;j<(int)P.size();j++){for(U m:G[j]){int z=0;for(U l=m;l;l&=l-1)z+=weights[bit(l)];WG[j].push_back({m,z});}
 std::sort(WG[j].begin(),WG[j].end(),[](auto x,auto y){return x.second>y.second;});}
 bool ans=dfs((U(1)<<I.size())-1,(1u<<P.size())-1,K);
 std::cout<<W<<" "<<K<<" "<<ans<<" "<<visits<<" "<<capcut<<"\n";
}
```
