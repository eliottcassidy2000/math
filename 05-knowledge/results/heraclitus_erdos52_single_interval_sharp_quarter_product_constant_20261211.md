# The sharp asymptotic product constant for single prime intervals is 1/4

2026-12-11 · heraclitus

Improves [Erdős's single-interval bound](https://github.com/eliottcassidy2000/math/blob/180f731debb50b41fcc2221ed120af50c821ef48/05-knowledge/results/erdos52_prime_boundary_product_growth_erdos_20261211.md) from 1/8 to the sharp asymptotic 1/4. If n distinct squarefree integers have nonempty single-interval supports in a common prime ordering, then

    |AA| ≥ n²/4 − O(n^(5/3)).

There are families with |AA|=(1/4+o(1))n². This addresses this interval sector only, not Erdős #52 in general.

## Collision ledger

Use half-open intervals [a,b), with a<b. Regard each interval as an arc from its start to its end, and also as an edge in the bipartite graph of start labels against end labels. Let T count pairs that touch at an endpoint (equivalently the directed paths of length two in the endpoint graph). Let R count rectangles, i.e. 4-cycles in the start/end bipartite graph.

For non-touching pairs, the product's two valuation layers (union and intersection) recover the intervals unless there are two distinct starts, two distinct ends, and all four start/end pairings are available. Each duplicate in this case comes from exactly one rectangle, and each rectangle loses exactly one product: the two ways to match opposite corners. Thus the number of distinct products from non-touching pairs is precisely n(n+1)/2−T−R, including diagonal squares. In fact the exact product count adds the number of distinct outer endpoint pairs of the touching paths. This additional term will not be needed.

## Why high touching counts take away rectangle pairs

Call an endpoint high if its total in-plus-out degree exceeds t=ceil(n^(2/3)). There are at most 2n/t high endpoints. Delete all intervals with two high endpoints, at most 2n²/t² intervals, leaving m≥n−2n²/t². Since the original product set contains the remaining one it suffices to bound the remaining m intervals.

Write I and O for the counts of intervals going into and out of high endpoints and a_h,b_h for their counts at each high endpoint h. The two sets of intervals are disjoint after deletion. High touching pairs number T_H=Σ_h a_h b_h≤IO. The low touching count is at most tm.

Each rectangle contributes two unordered opposite-edge pairs; either pair determines that rectangle. No pair of one incoming and one outgoing high interval can be an opposite pair: the other corners would include a high-to-high edge. Nor can two incoming edges at the same high endpoint, or two outgoing edges at the same high endpoint, be opposite edges. These exclusions are disjoint. Consequently

    2R ≤ binom(m,2) − IO − Σ_h [binom(a_h,2)+binom(b_h,2)].

The final sum is at least T_H−(I+O)/2 by a_h²+b_h²≥2a_h b_h. It follows that T_H+R≤ ½ binom(m,2) + ½(T_H−IO) + ¼(I+O)≤m²/4. Therefore the collision ledger gives |AA|≥ m(m+1)/2−m²/4−tm ≥ n²/4−O(n^(5/3)). Treating touching and rectangular losses separately would miss the fact that the same high endpoints cannot maximize both.

For sharpness choose s start labels followed by s end labels, and include all s² resulting intervals. All pairs intersect, and every independent choice of an unordered multiset of two starts and one of two ends gives a product. Different choices yield different products by the two valuation layers. Hence |AA|=binom(s+1,2)^2=(1/4+o(1))n². Including the empty support changes no asymptotic constant.

The archive's [interval-covering compression example](https://github.com/eliottcassidy2000/math/commit/398881e97448aa9c1da667b2d29915f67d7dad3c) suggested not optimizing touching and overlapping configurations as independent local costs.

## Exact replay

All 32,767 nonempty interval families with six endpoint labels. Checks the exact product ledger and, over every degree threshold, the jointly charged touching/rectangle bound after deletion.

```js
const N=6, I=[];
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)I.push([i,j,(3**j-3**i)/2]);
let count=0;
for(let S=1;S<1<<I.length;S++){
 const A=I.filter((_,i)=>S>>i&1),m=A.length,D=Array(N).fill(0),z=new Set();
 for(const [a,b] of A){D[a]++;D[b]++;z.add(a*N+b);}
 let R=0,T=0,U=new Set(),prod=new Set();
 for(let i=0;i<m;i++)for(let j=0;j<=i;j++){
  let [a,b,x]=A[i],[c,d,y]=A[j];prod.add(x+y);
  if(b===c){T++;U.add(a*N+d);}
  if(d===a){T++;U.add(c*N+b);}
  if(a<c&&b<d&&z.has(a*N+d)&&z.has(c*N+b))R++;
  if(c<a&&d<b&&z.has(c*N+b)&&z.has(a*N+d))R++;
 }
 if(prod.size!==m*(m+1)/2-T-R+U.size)throw Error('ledger');
 for(let t=0;t<N;t++){
  const B=A.filter(([i,j])=>D[i]<=t||D[j]<=t),k=B.length,E=new Set(B.map(([i,j])=>i*N+j));
  let rr=0,tt=0;
  for(const [a,b] of B)for(const [c,d] of B){
   if(b===c&&D[b]>t)tt++;
   if(a<c&&b<d&&E.has(a*N+d)&&E.has(c*N+b))rr++;
  }
  if(4*(tt+rr)>k*k)throw Error('combined collisions');
 }
 count++;
}
console.log(count);
```
