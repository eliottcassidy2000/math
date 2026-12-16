# Small-head Schläfli lift: charge adjacent exterior projections jointly

This strengthens the [five-page exterior bound](https://github.com/eliottcassidy2000/math/blob/41f88d25f41d6f6ecd659eb9e8de163cfb9fb21e/research/erdos600-order62-five-page-exterior-charge.md) for smaller maximum fibers. This is the page-local Schläfli host, not a resolution of [Erdős #600](https://www.erdosproblems.com/600).

**New bounds.** In a graph in this host with more than 648 edges, the maximum head c must see a neighboring pair of at least the mass in the last column:

| Largest fiber c | Previous five-page test, rerun for c | New necessary pair mass |
|---|---:|---:|
| 12 | 1 | 2 |
| 13 | 1 | 3 |
| 14 | 1 | 4 |
| 15 | 1 | 5 |
| 16 | 2 | 6 |
| 17 | 2 | 7 |
| 18 | 8 | 10 |
| 20 | 14 | 15 |

For example, c=18 with pair cap 9 now has upper bound 648 instead of 665; c=20 and pair cap 14 has bound 642 instead of 652. The strengthening does not move the same threshold for c=19 or 21–31. It is a reduction, not an assertion that the remaining configurations are attainable.

**What changed in the proof.** Fix the actual five head pairs, their total mass m, their sum b of larger fiber sizes, and exterior mass v=62−c−m. Let t be the cap on any pair mass. An exterior base vertex has weight w equal to the sum of the masses of head-neighbor fibers to which it can project; w≤b. The base host has the Schläfli-complement parameters (27,10,1,5). The exterior graph is triangle-free. Two adjacent exterior vertices share at most one head-neighbor projection because an edge has just one common base neighbor. Hence their two weights together are at most D=min(2b,m+t,m+c): four pairs contribute at most their full mass, and the common pair contributes at most its mass plus the imbalance of that pair. Missing projections only reduce this.

Let E be the *actual* exterior/exterior edge count and M the mixed edge count. The archived charge gives M≤4E. The projection sum bounds M by Σw_i x_i, where x_i is the exterior fiber mass. Thus for any μ in [0,1], E+M≤(5−4μ)Σ_(ij exterior edges)x_ix_j+μΣw_i x_i. The right side can be maximized on a clique without increasing total mass: when two nonadjacent vertices have positive mass, move it all to the endpoint with the larger linear coefficient. The exterior is triangle-free, so one vertex or an edge suffices in this **relaxation**. Do not enforce original fiber cap c on the merged weights. For edge masses x≥y with x+y=v, its linear term is at most x b+y(D−b). Maximize over integral y=0,…,floor(v/2), then minimize over μ=j/8, j=0,…,8. This couples the geometry of the two exterior charges before taking their upper envelope. It is not a claim that the minimax bound is exact.

**The c=12 endpoint.** With pair cap 1, every head page is empty and m can only be 0,…,5. The new upper bounds in that order are 625,649,648,647,646,645. The only possible exception is m=1, v=49, requiring 600 exterior edges and all 49 possible mixed edges. Then every exterior vertex has a mixed edge to the sole occupied head-neighbor vertex. On the base, its neighbors induce a matching plus isolated vertices, since each edge to that vertex has only one common neighbor. Thus the occupied exterior bases induce a matching. Since their fiber sizes x,y are at most 12, xy≤6(x+y) on each matching edge, bounding exterior edges by 294, contradiction.

**Exact replay.** Take local(a,b,c) from the [five-page verifier](https://github.com/eliottcassidy2000/math/blob/41f88d25f41d6f6ecd659eb9e8de163cfb9fb21e/research/erdos600-order62-five-page-exterior-charge.md); the rest is below. It uses exact small integer values. The state is (total mass, sum of larger sides); keeping the same state for both exterior charges also independently improves the c=20 cutoff before using the base adjacency argument.

```js
function check(c,t){
 const S=62-c,G=Array.from({length:t+1},(_,m)=>
  Array.from({length:(m>>1)+1},(_,a)=>[m-a,a?local(a,m-a,c):0])
   .filter(([b])=>b<=c));
 let F=Array.from({length:S+1},()=>new Int16Array(S+1).fill(-10000));
 F[0][0]=0;
 for(let q=0;q<5;q++){
  const N=F.map(row=>row.map(()=>-10000));
  for(let m=0;m<=S;m++)for(let b=0;b<=m;b++)if(F[m][b]>=0)
   for(let l=0;l<=t&&m+l<=S;l++)for(const [s,e] of G[l])
    N[m+l][b+s]=Math.max(N[m+l][b+s],F[m][b]+e);
  F=N;
 }
 const results=Array(S+1).fill(-10000);
 for(let m=0;m<=S;m++)for(let b=0;b<=m;b++)if(F[m][b]>=0){
  const v=S-m,D=Math.min(2*b,m+t,m+c);
  let cap=Infinity;
  for(let j=0;j<=8;j++){
   let g=0;
   for(let y=0;2*y<=v;y++){
    const x=v-y;
    g=Math.max(g,j*(x*b+y*(D-b))+(40-4*j)*x*y);
   }
   cap=Math.min(cap,Math.floor(g/8));
  }
  results[m]=Math.max(results[m],F[m][b]+cap);
 }
 return results;
}
for(const [c,t,w] of [[13,2,646],[14,3,645],[15,4,644],[16,5,636],
                       [17,6,634],[18,9,648],[20,14,642]]){
 if(Math.max(...check(c,t))!==w)throw Error([c,t,w]);
}
if(check(12,1).slice(0,6).join()!=='625,649,648,647,646,645')throw Error('endpoint');
```
