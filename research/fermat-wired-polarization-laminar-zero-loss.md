# Laminar wiring: exact polynomial-time zero-loss test

Fix a prime p. Row margins a_i and leg margins m_e are arbitrary nonnegative integers of equal total. The allowed row sets S_e are laminar: each two are disjoint or nested. Zero p-adic multinomial loss can be decided in time polynomial in the binary input sizes, even when the cycle rank is unbounded. This complements the [arbitrary-wiring exact-cover reduction](https://github.com/eliottcassidy2000/math/blob/5cbcaf2950f17a524b1e9abe2c7fe60eab65669b/research/moonshine-wired-polarization-zero-loss-np-complete.md), [treewidth-two Subset Sum reduction](https://github.com/eliottcassidy2000/math/blob/d16f2f0c97567668572ef6fc54f545d434eddb1d/research/moonshine-wired-polarization-treewidth-two-subset-sum.md) and [block-cut seam](https://github.com/eliottcassidy2000/abstract-structures/blob/5ef261785c4d1b94020c18d15cc3cd5dce0e999a/research/moonshine-wired-polarization-block-cut-exact-seam.md). The classical [divisible-size bin packing](https://doi.org/10.1016/0885-064X(87)90009-4) comparison has no varying laminar eligibility tree.

## Proof

By Legendre, a leg has zero loss iff its allocation has no carries in base p. Replace the leg by its own radix chunks: its digit at k counts indivisible pieces of size p^k supported on S_e. Carry-free allocations give chunk assignments and conversely, since a leg has at most p-1 pieces of each size. Equal total forces all rows to fill.

In any support with remaining capacities u_i, keep Q_j = sum_i floor(u_i/p^j). To place size p^k, choose the row whose least nonzero radix digit at or above k has the lowest index h among available rows. Subtracting p^k reduces Q_j by p^(k-j) at j<=k, by one at k<j<=h, and by zero at j>h. A digit in positions k through j-1 exists in some row iff Q_k-p^(j-k)Q_j>0. Thus the chosen row avoids all avoidable losses in Q_j simultaneously. Repeating for t chunks gives precisely
```
require t <= Q_k;
Q'_j = Q_j - t p^(k-j)                      for j <= k;
Q'_j = min(Q_j, floor((Q_k-t)/p^(j-k)))      for j > k.
```
For the second line iterate the one-chunk formula using the falling Q_k. Both updates are coordinatewise monotone, so a dominating profile continues to dominate after every later batch. This also proves simultaneous optimality over every packing of the processed chunks in a single support.

Work bottom-up on the inclusion tree, adding singleton leaves and the all-rows root; combine duplicate supports, ignore zero legs, and reject a positive leg with empty support. At each node add the profiles of the children, then pack batches whose support is exactly that node. Disjoint child sets make their profiles additive. Any competing allocation can be examined in the same bottom-up order, because all placements in the finished competitor are disjoint. By induction the algorithm dominates its residual capacities at the end of every subtree. It therefore succeeds whenever a zero-loss allocation exists and, if total demand is below capacity, simultaneously maximizes all residual profile coordinates. The number of batches is bounded by the number of occupied digit positions per support, not by the number or total weight of chunks. Each update uses O(L) big-integer operations for L radix positions. This proves the decision bound, not a minimum-positive-loss formula.

## Crossing failure

Three rows have capacities (2,2,2). Two unit chunks can use {1,2}, a size-two chunk can use {2,3}, and two units are forced to row 3. Sending the first two units to row 1 succeeds; sending both to row 2 fails. Both have the very same profile on {1,2}. The crossing support is sensitive to which row survived. The profile is a complete interface only for future demands that treat the entire support uniformly.

## Independent replay

Enumerates every named chunk placement on each small board and compares every residual coordinate, not just feasibility. 24,000 boards checked at 2, 3 and 5: 6,037 feasible, 17,963 infeasible.

```js
let z=190312;
const rng=n=>((z=Math.imul(z,1664525)+1013904223>>>0)>>>8)%n;
let count=0, yes=0, nz=0;
for(let it=0;it<24000;it++){
 const p=[2,3,5][it%3], L=5, pow=Array.from({length:L},(_,j)=>p**j);
 const cap=Array.from({length:5},()=>1+rng(10));
 const support=[[0],[1],[2],[3],[4],[0,1],[2,3],[0,1,2,3],[0,1,2,3,4]];
 const chunks=Array.from({length:2+rng(9)},()=>[rng(9),rng(3)]);
 const nodes=support.map((_,i)=>Array(L).fill(0));
 for(const [i,k] of chunks)nodes[i][k]++;
 const parent=[5,5,6,6,8,7,7,8];
 const Q=support.map((_,i)=>pow.map(b=>i<5?Math.floor(cap[i]/b):0));
 let ok=true;
 for(let i=0;i<9&&ok;i++){
  for(let k=0;k<L;k++){
    const t=nodes[i][k],old=Q[i][k];if(!t)continue;
    if(t>old){ok=false;break;}
    Q[i]=Q[i].map((q,j)=>j<=k?q-t*pow[k-j]:Math.min(q,Math.floor((old-t)/pow[j-k])));
  }
  if(i<8)for(let j=0;j<L;j++)Q[parent[i]][j]+=Q[i][j];
 }
 const remaining=cap.slice(), order=chunks.slice().sort((a,b)=>b[1]-a[1]||support[a[0]].length-support[b[0]].length);
 let best=Array(L).fill(0),exists=false;
 function rec(i){
   if(i===order.length){exists=true;for(let j=0;j<L;j++)best[j]=Math.max(best[j],remaining.reduce((s,r)=>s+Math.floor(r/pow[j]),0));return;}
   const [t,k]=order[i],v=pow[k];for(const j of support[t])if(remaining[j]>=v){remaining[j]-=v;rec(i+1);remaining[j]+=v;}
 }
 rec(0); if(ok!==exists||ok&&Q[8].some((q,j)=>q!==best[j]))throw Error(JSON.stringify({p,cap,chunks,Q,best,ok,exists}));
 count++;yes+=ok;nz+=!ok;
}
console.log({count,yes,nz});
```
