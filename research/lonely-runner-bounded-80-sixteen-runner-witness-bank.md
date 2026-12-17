# Exact bounded Lonely Runner certificates at sixteen, seventeen, and eighteen runners

For **sixteen total runners**, every set of at most fifteen distinct positive integer speeds in [1,88] has a lonely time at radius 1/16. The same exact procedure gives the **seventeen- and eighteen-runner** thresholds for respectively sixteen and seventeen positive speeds in [1,72]. Negative relative speeds can be replaced by their absolute values, and common speed factors can be canceled. This is unconditional in these bounded boxes: the certificates do not assume the lower runner cases.

This is a complementary direction to the [conditional sixteen-runner global product reduction](https://github.com/eliottcassidy2000/math/blob/2a9924cedca1f7e1a2665d4363835eb446efb2ff/research/lonely-runner-sixteen-largest-speed-ellipsoid-flag-bound.md) and [the above-capacity endpoint test](https://github.com/eliottcassidy2000/math/blob/666b0eda576d9637ae488bfb8972f3946222ffb3/research/lonely-runner-synchronized-endpoints-beat-shift-capacity.md). For context, [Peng’s near-2n preprint](https://arxiv.org/abs/2612.20846) is an asymptotic bounded-speed family; the small runner counts and the exact larger caps above are from the replay here.

## Finite proof

Let k be the moving count threshold and M the speed cap. For each reduced time a/q with 0<a/q≤1/2 and q≤2M make the **bad-speed mask**
```
B_(a/q) = {v∈[1,M] : (k+1) min(av mod q, −av mod q)<q}.
```
Any set of k or fewer speeds with no witness on the grid must hit every mask. Conversely a set disjoint from at least one mask has a witnessed lonely time. Discarding a mask containing another preserves the hitting problem.

The grid is also exact for the optimal loneliness of any set in this box, though exactness is not required for the positive result. On the time circle the minimum of the distances is piecewise linear with nonzero slopes. A maximum occurs at a cusp of one distance (denominator dividing 2v), or where active branches of opposite slopes cross (denominator dividing v+w). Reflection lets us restrict to half the circle. All are in the proposed grid.

The search chooses an uncovered mask with fewest available speeds. Every completion chooses some speed from it. Branch on the **first** chosen speed in a fixed branch ordering, deleting it and all earlier choices from further availability. Two safe pruning bounds are used:

* The sum of the k largest remaining single-speed coverage counts is an upper bound for how many masks k speeds can hit. Overlaps in that bound are allowed and only make it larger.
* Any set of pairwise disjoint masks needs one speed in each. A greedy packing of actual disjoint masks gives a lower bound; no optimality of the greedy packing is required.

The definitive runs returned no hitting set:

| moving k | cap M | reduced masks | search nodes |
|---:|---:|---:|---:|
| 15 | 88 | 1140 | 3,557,846 |
| 15 | 80 | 943 | 1,292,482 |
| 16 | 72 | 749 | 385,370 |
| 17 | 72 | 744 | 472,910 |

The smallest hitting set in each box is exactly k+1: absence up to k is above, and the speeds 1,2,…,k+1 hit every strict bad mask at radius 1/(k+1) by the pigeonhole argument on the k+2 circle points 0,t,…,(k+1)t. This is exact cardinality for the three *boxes*, not a global runner result.

## Replay

Save as C++ and run, e.g., g++ -O3 -std=c++17 verify.cpp -o verify; ./verify 88 15; ./verify 72 16; ./verify 72 17. This code uses the GCC/Clang 128-bit unsigned integer extension and expects M≤128. Exact integers and bitmasks only.

```cpp
#include <bits/stdc++.h>
using namespace std;
using U=__uint128_t;
uint64_t N=0, dis=0, cov=0;
vector<int> picked;
static inline int pop(U a){return __builtin_popcountll((uint64_t)a)+__builtin_popcountll((uint64_t)(a>>64));}
static inline int pos(U a){return (uint64_t)a?__builtin_ctzll((uint64_t)a):64+__builtin_ctzll((uint64_t)(a>>64));}
bool search(vector<U> V,U allowed,int k){
 ++N;if(V.empty())return true;if(!k)return false;
 U m=0;
 int small=129; vector<U> T; T.reserve(V.size());
 for(U a:V){a&=allowed;if(!a)return false;T.push_back(a);int c=pop(a);if(c<small){small=c;m=a;}}
 if(small>1){
 array<int,128> deg{};
 for(U a:T)while(a){++deg[pos(a)];a&=a-1;}
 auto d=deg;nth_element(d.begin(),d.begin()+k,d.end(),greater<int>());
 if(accumulate(d.begin(),d.begin()+k,0)<int(T.size())){cov++;return false;}
 // An actual set of mutually disjoint time rows gives a valid lower bound.
 sort(T.begin(),T.end(),[](U a,U b){return pop(a)<pop(b);});
 U taken=0;int lb=0;
 for(U a:T)if(!(a&taken)){taken|=a;if(++lb>k){dis++;return false;}}
 }
 vector<pair<int,U>> candidates;
 while(m){U b=m&-m;m^=b;int g=0;for(U a:T)g+=bool(a&b);candidates.push_back({g,b});}
 sort(candidates.rbegin(),candidates.rend());
 for(auto [g,b]:candidates){
  vector<U> next;next.reserve(T.size()-g);
  for(U a:T)if(!(a&b))next.push_back(a);
  picked.push_back(pos(b)+1);
  if(search(move(next),allowed&~b,k-1))return true;
  picked.pop_back();
  allowed&=~b;
 }
 return false;
}
int main(int argc,char**argv){
 int M=atoi(argv[1]),k=atoi(argv[2]);set<U> S;
 for(int q=2;q<=2*M;q++)for(int a=1;2*a<=q;a++)if(gcd(a,q)==1){
  U f=0;for(int v=1;v<=M;v++)if((k+1)*min(a*v%q,q-a*v%q)<q)f|=(U)1<<(v-1);
  S.insert(f);
 }
 vector<U> R(S.begin(),S.end()),V;
 sort(R.begin(),R.end(),[](U a,U b){return pop(a)<pop(b);});
 for(U a:R)if(none_of(V.begin(),V.end(),[a](U b){return (a&b)==b;}))V.push_back(a);
 cerr<<M<<" "<<k<<" clauses "<<V.size()<<"\n";
 bool ok=search(V,M==128?~(U)0:((U)1<<M)-1,k);
 cout<<(ok?"SAT":"UNSAT")<<" nodes="<<N<<" coverage="<<cov<<" packing="<<dis<<" witness";
 for(int i:picked)cout<<" "<<i;cout<<"\n";
}
```

The [Gilbreath finite guard bank](https://github.com/eliottcassidy2000/math/blob/b359adf6547fcd965f46b17c36a2b999371576e4/research/gilbreath-two-hit-wheel-split-sharp-rainbow-cycle-span.md) suggested separating an exact hitting certificate from capacity; the [older runner endpoints](https://github.com/eliottcassidy2000/math/blob/ae42f1c05f95a62efee128b494545f6a6329ef16/07-reflections/lonely-runner-shape-questions-s379.md) suggested keeping strict safe endpoints; and the [rooted tournament read](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) suggested branching on an actual sparse observation rather than just counting choices. The unbounded cases remain open in this work.
