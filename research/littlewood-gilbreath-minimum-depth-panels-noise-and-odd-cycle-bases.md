# Minimum-depth anonymous panels can be made less noisy

The [ballot scheme](https://github.com/eliottcassidy2000/math/blob/2f4889c6c76b0b88742a5f7074b5660d551af4e8/research/nemenyi-gilbreath-ballot-panels-optimal-depth-and-total-draws.md) minimizes panel count, depth, and total targeted thinning steps. Those constraints leave room to improve conditioning. With half-survival per targeted step and errors measured in sup norm on each panel's reported binomial moments, the exact best inverse norm from those moments to named **inclusion moments** is:

| Names | Panel depths | Ballot design | Best at the same depths | Number of optimal pair banks with the missing singleton fixed |
|--:|:--|--:|--:|--:|
| 4 | 0,1,1,1,2,2 | 28 | **20** | 6 |
| 5 | 0,1,1,1,1,2,2,2,2,2 | 65 | **41** | 12 |

One optimal four-name design reads the pairs **12,23**; one five-name design reads **12,13,23,24,35**. Both keep the empty panel and every singleton except 1. At five names the same optimal pair bank has norm 38 on the triple layer, so the two-name layer is the worst. The first and co-singleton layers use only the empty and singleton panels and have smaller norms. These are static exact rank/conditioning results for fixed depths and probability, not sampling bounds, total variation for recovered point masses, or an estimate for the actual primes.

## Why the missing pairs form an odd-cycle basis

Write the unknown two-name moments as edge weights x(i,j) on K_n. The empty panel gives their sum E. If p is the deletion probability, singleton i reports E−pD_i, where D_i is the incident weight at i. The one singleton not queried is recovered by the identity `sum D_i=2E`. The pair panel ij reports E−p(D_i+D_j)+p²x(i,j), so the queried edge weight is solved directly.

For the unqueried graph G, the remaining problem is its **unsigned vertex-edge incidence matrix**, with one column per unqueried pair. At the minimum number of panels, G has n edges. Its incidence matrix is invertible if and only if every component is an odd unicycle. Indeed, a row dependence must alternate signs across edges; this leaves a dimension on precisely the bipartite components. Full rank and equal total numbers of edges and vertices also force edge=vertex in each component. An odd cycle then fixes the alternating ambiguity, and attached trees peel off by leaf elimination. For the complementary layer, replace the two-name words by their complements; the panel matrix is row-scaled and has the same form with survival factor inverted, so its nonsingularity test is identical.

This makes the coding choice structural: the ballot bank leaves a triangle with all other vertices attached at 1. On four names an optimal bank instead leaves the triangle on 1,3,4 with the one leaf at 4. The number of steps is the same; the edge where the missing singleton must be reconstructed is in a different position.

## Sharp small census and the ballot formula

With the missing singleton fixed, every minimum-depth design at n=4 or 5 is in the enumeration: the shallow rows must be independent, so the singleton choices are distinct; a repeated target in a depth-two panel has degree at most one and cannot count toward the required complementary dimension. Thus choose exactly binom(n,2)−n distinct pair panels. To bound conditioning below it suffices to use the middle layer (its panel matrix is square); the best examples also realize the bounds on the other layers. At p=1/2, scale the matrix by four and invert by fraction-free integer elimination. Row absolute sums are the exact sup-norm inverse costs. The checks below include both middle layers for n=5.

For context, the ballot scheme's exact two-name inverse norm for n≥5 and 0<p<1 is
```
[4 (binom(n−1,2)−1) − 2(n−1)p + p²] / p².
```
Its worst edge is 23. To see this, multiply the inverse rows by p². A queried edge has row norm 4; a missing edge 1j with j≥4 has norm 4(n−2)−2p. Edge 23 is `sum(D_2,...,D_n)−E−sum(queried edges)`, giving the displayed numerator. Edges 12 and 13 have the same type of numerator with binom(n−2,2) instead of binom(n−1,2)−1 and n−2 instead of n−1. The signs used in summing rows follow from 0<p<1. At n=4 a missing edge 1j is worst, giving 28 at p=1/2.

```js
function exact(n,T,layer=2){
 const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
 const P=Array.from({length:1<<n},(_,i)=>i).filter(x=>pop(x)===layer),A=[0,...Array.from({length:n-1},(_,j)=>1<<(j+1)),...T],N=P.length;
 const B=A.map((x,i)=>[...P.map(y=>1n<<BigInt(2-pop(x&y))),...P.map((_,j)=>i===j?1n:0n)]);
 let prev=1n;
 for(let k=0;k<N;k++){
  const i=B.findIndex((u,i)=>i>=k&&u[k]!==0n);if(i<0)return null;
  [B[i],B[k]]=[B[k],B[i]];
  const v=B[k][k];
  for(let i=0;i<N;i++)if(i!==k){
   for(let j=0;j<2*N;j++)if(j!==k){
    let u=v*B[i][j]-B[i][k]*B[k][j];
    if(u%prev!==0n)throw Error("non-exact division");
    B[i][j]=u/prev;
   }
   B[i][k]=0n;
  }
  prev=v;
 }
 let b=0n,d=prev<0n?-prev:prev;
 for(let i=0;i<N;i++){
  if(B[i][i]!==prev)throw Error("diagonal");let z=0n;
  for(let j=N;j<2*N;j++)z+=B[i][j]<0n?-B[i][j]:B[i][j];
  if(z>b)b=z;
 }
 if(4n*b%d)throw Error("nonintegral norm");
 return Number(4n*b/d);
}
function census(n){
 const P=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)P.push((1<<i)+(1<<j));
 const k=P.length-n,bank={},example={};
 function go(i,T){if(T.length===k){let x=exact(n,T);const y=exact(n,T,n-2);const k=x===null||y===null?"singular":String(Math.max(x,y));bank[k]=(bank[k]??0)+1;example[k]??=T;return;}
 for(let j=i;j<=P.length+T.length-k;j++)go(j+1,[...T,P[j]]);}
 go(0,[]);return {bank,example};
}
for(const [n,goal,num] of [[4,20,6],[5,41,12]]){
 const c=census(n);
 const best=Math.min(...Object.keys(c.bank).filter(x=>x!=="singular").map(Number));
 if(best!==goal||c.bank[best]!==num)throw Error(JSON.stringify(c));
 console.log(n,c);
}
```
