# A 29-site real-rooted count with sixteen permanently nonreal pair projections

**Finite exact, stable under every later clean continuation.** Extend the [25-site cap-83 core](https://github.com/eliottcassidy2000/math/blob/6766337bbd948e2c72a02de4a54d43416bda0d50/research/gilbreath-cap83-joint-poisson-binomial-on-25-sites.md) by half-offsets **50,104,170,308**. At cap 293 the 29-site count has **29 distinct real roots**. Nevertheless exactly **16 of its 406 two-site projections** have nonreal roots at that cap, and all 16 stay nonreal under every finite subset of later primes. The other pairs stay real-rooted. This raises the [28-site joint-only lower bound](https://github.com/eliottcassidy2000/math/blob/9807ecbd23c5c48fc14fcbab34301a84a03ae657/research/gilbreath-cap83-joint-root-certificate-with-permanent-pair-obstructions.md) to 29; it does not prove a maximum.

Examples of persistent bad pairs within this real-rooted count are (15,104) and (15,308). They share site 15, so even discarding one bad pair's second endpoint does not remove the other. The [joint-residue atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/17afea4e749118157216e82a3f6407ad4314f30e/abstract-concepts/gilbreath-shift-thirty-joint-residue-weights.md) explains why that distinction is invisible to an unlabeled count.

## Exact root and projection certificates

For each prime let a be its number of endpoint-compatible residues, and let b(T) count the distinct legal residues occupied by a subset T of the displayed sites. Accumulate J_j by summing prod(a−b(T)) over all j-subsets. Then the cleared-denominator generating polynomial at z=1−u is sum_j J_j(−u)^j. Group sites by their status vectors across primes (protected, unique legal residue, or named shared legal residue). A shared bucket is counted once if any chosen site in it survives in T. This computes the polynomial by multiplicities without pretending collisions are independent. The replay verifies alternating signs at 30 rational arguments, enough for all 29 roots. Direct residue checks give a collision-free tail after 293; beyond the span there are no more checks. [Clean thinning preserves real-rootedness](https://github.com/eliottcassidy2000/math/blob/d6afc00f1153a85a5012fa4281a54839c30c3f18/research/gilbreath-collision-free-tail-poisson-binomial-convex-order.md).

For a pair, let p_i and p_j be the marginal survivals and v its joint survival at 293. The pair's quadratic is nonreal exactly when v>((p_i+p_j)/2)^2. Later clean primes multiply the ratio v/((p_i+p_j)/2)^2 by factors 1−1/(a−1)^2. Their total possible loss is at most
```
sum_(q>293 prime) 1/(q−12)^2
  <= 2/281² + 1/(3·281).
```
Indeed q=6k±1 with k>=49 and a>=q−11; use an integral bound on the decreasing summand. At cap 293, all 16 bad pairs have relative margin 1−((p_i+p_j)/2)^2/v strictly larger than that loss. The clean factors never increase the ratio, so the other 390 cannot become bad. This is a check of each named pair, not an implication from the degree-29 polynomial.

## Replay

Save the snippets as `count.cpp` and `check.py`. Run `g++ -O3 count.cpp -lgmpxx -lgmp -o count && ./count | python3 check.py`.

```cpp
#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;using N=mpz_class;
vector<int>E={0,30,62,99,137,167,215,245,275,305,335},core={15,48,63,69,102,105,117,120,123,132,147,159,183,189,198,204,207,222,228,237,258,288,294,300,303},C={20,308,2,50,194,119,104,209,218,170,257,68,224,140};
bool p(int x){for(int d=2;d*d<=x;d++)if(x%d==0)return false;return x>=2;}
int main(){C={-1};core.insert(core.end(),{308,50,104,170});
 for(int t:C){
  auto W=core;if(t>=0)W.push_back(t);int dim=W.size();vector<int>a,ps; vector<vector<int>>v;
  for(int q=84;q<=293;q++)if(p(q)){
   ps.push_back(q);vector<int>w;set<int>H;map<int,int>cnt;
   for(int e:E)H.insert(e%q);a.push_back(q-H.size());
   for(int x:W)if(!H.count(x%q))cnt[x%q]++;
   for(int x:W){int r=x%q;w.push_back(H.count(r)?0:cnt[r]==1?1:r+2);}v.push_back(w);
  }
  int L=a.size();map<vector<int>,int>bag;
  for(int i=0;i<dim;i++){vector<int>x;for(auto &w:v)x.push_back(w[i]);bag[x]++;}
  vector<pair<vector<int>,int>>G(bag.begin(),bag.end());
  vector<int>active(L);vector<vector<int>>occ(L,vector<int>(300));vector<N>J(dim+1);
  function<void(int,int,long long)>dfs=[&](int i,int n,long long weight){
   if(i==(int)G.size()){N z=(long)weight;for(int j=0;j<L;j++)z*=a[j]-active[j];J[n]+=z;return;}
   auto &[U,c]=G[i];long long b=1;
   for(int k=0;k<=c;k++){
    dfs(i+1,n+k,weight*b);if(k==c)break;b=b*(c-k)/(k+1);
    for(int j=0;j<L;j++){int x=U[j];if(x==1||(x>1&&occ[j][x]++==0))active[j]++;}
   }
   for(int j=0;j<L;j++){int x=U[j];if(x==1)active[j]-=c;else if(x>1){occ[j][x]-=c;if(!occ[j][x])active[j]--;}}
  };
  dfs(0,0,1);cout<<t;for(auto x:J)cout<<" "<<x;cout<<endl;
 }
}
```

```python
import sys
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
points=[0,1019568,1027825,1036883,1046907,1057984,1070184,1083576,1098244,1114298,1131878,1151150,1172285,1195402,1220436,1246743,1272741,1298590,1327724,1361732,1399641,1442392,1492668,1552786,1624847,1712218,1821046,1963276,2167296,2289860]
_,*J=map(int,sys.stdin.readline().split())
assert len(J)==30 and J[-1]>0 and len(points)==30
def sign(v):
 d=10**6; q=J[-1]; D=d
 for c in reversed(J[:-1]):q=-q*v+c*D;D*=d
 return (q>0)-(q<0)
assert [sign(v) for v in points]==[(-1)**i for i in range(30)]
S=[15,48,63,69,102,105,117,120,123,132,147,159,183,189,198,204,207,222,228,237,258,288,294,300,303,308,50,104,170]
E=[0,30,62,99,137,167,215,245,275,305,335]
def primes(a,b):
 return [p for p in range(a,b+1) if p>=2 and all(p%d for d in range(2,isqrt(p)+1))]
for p in primes(294,335):
 h={e%p for e in E};r={x%p for x in S}
 assert len(r)==29 and not h&r
def survive(T):
 ans=F(1)
 for p in primes(84,293):
  h={e%p for e in E};a=p-len(h);b=len({t%p for t in T}-h)
  ans*=F(a-b,a)
 return ans
single={x:survive([x]) for x in S}
eta=F(2,281**2)+F(1,3*281)
bad=[]
for x,y in combinations(sorted(S),2):
 j=survive([x,y]);delta=1-(single[x]+single[y])**2/(4*j)
 if delta>0:
  assert delta>eta
  bad.append((x,y))
assert len(bad)==16 and (15,308) in bad and (15,104) in bad
print("29 alternating brackets and 16 persistent nonreal pairs verified")
```

The independent Bernoulli representation is only a statement about the total count. It neither gives independence of physical sites nor a prime-occurrence model.
