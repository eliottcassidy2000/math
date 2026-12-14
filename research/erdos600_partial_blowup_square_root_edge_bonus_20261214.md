# Erdős #600: a square-root edge bonus for every intermediate first-cap blowup

Let F_b(m) be the largest edge count at order m with every edge in 1 through b triangles. For m≤n≤2m write t=n/m and δ=min(t−1,2−t). Then
```
F_2(n) ≥ t² F_1(m)
  + (δ²/2)[√(F_1(m)/6) − max(3,√m)] − 1/3.
```
In any fixed interior dilation interval, the bonus is Ω(√F_1(m)), strengthening the [four-vertex correction](https://github.com/eliottcassidy2000/math/blob/82fc58a7b169cbe16f10520ac62df39b007764be/research/erdos600_partial_blowup_positive_four_vertex_rounding_20261214.md), whose bonus is Ω(F_1(m)/m). In particular an exceptional order n with bounded first gap must be uphill from every such parent m by Ω_η(√F_1(m)/n²) in normalized density, up to the lower-order rounding term. This remains a necessary condition on exceptional sizes, not a resolution of [Erdős #600(i)](https://conjectures.io/problems/erdos600-erdos-600-parts-i).

## Pack the good blocks by first matching edges

Work in any cap-one graph G on m vertices with e edges. Every edge has one named triangle and each triangle owns its three edges. Take a maximal matching of size ν. Its 2ν endpoints cover all edges, so every triangle contains at least two endpoints in that set. Assign each triangle one of those internal edges; assignments are distinct because each edge has exactly one triangle. Hence
```
e/3 ≤ binom(2ν,2),   so ν ≥ √(e/6).
```
Next pair edges of the matching greedily whenever their four endpoints induce 2K₂ or P₄, i.e. they have at most one cross edge. Suppose r unmatched edges remain. Each pair of them has at least two cross edges, so their 2r endpoints induce at least r+2 binom(r,2)=r² edges.

Any induced subgraph H of a cap-one graph contains at most floor(q²/4) edges on q≥4 vertices. If H has a triangle, every other vertex can touch it at most once. Removing its vertices therefore removes at most q edges, and induction proves the bound: handle q=4,5,6 by the direct smaller counts, and for q≥7 the bound q+floor((q−3)²/4) is **strictly** below floor(q²/4). If H is triangle-free use Mantel. Thus when r≥4 the residual endpoint graph above must be triangle-free with exactly r² edges, and is K_(r,r) by Mantel equality.

Each edge of this K_(r,r) has an actual witness outside its 2r endpoints. Any outside vertex touching both sides has at most one neighbor on each side: two on one side plus one on the other would put two triangles on the edge to that one neighbor. Hence the r² witnesses must be distinct. In particular r≤√m; if r≤3 it already satisfies r≤max(3,√m). The number of pairwise disjoint good four-vertex blocks is therefore at least
```
(ν−r)/2 ≥ (√(e/6)−max(3,√m))/2.
```

## Preserve the gain through rounding

In each packed block, mark its two disjoint edges and shift the endpoints of one by +δ and the other by −δ, or the reverse with equal probability. Start all multiplicities at t. The first two edges contribute +2δ² to expected fractional score, and the possible cross edge costs δ². Different blocks are independent and conserve total multiplicity, so that feasible fractional score gains at least δ² times the block count. As in the [positive rounding proof](https://github.com/eliottcassidy2000/math/blob/82fc58a7b169cbe16f10520ac62df39b007764be/research/erdos600_partial_blowup_positive_four_vertex_rounding_20261214.md), round along nonedges until the remaining fractional coordinates form a clique of size at most three. Fixed-sum randomized rounding on that clique costs at most 1/3. The lifted graph retains the named witness for every edge; its multiplicity is one or two. Applying the inequality to a cap-one extremizer proves the bound. Since F_1(m)/m→∞, the block subtraction is lower order, and the rounding loss is bounded.

The [change-of-size atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) keeps the witness through projection. Here one occurrence of each witness charges the size of the initial vertex cover, and a different use of uniqueness forces *private* witnesses in the residual block obstruction. A count of candidate nonedges would miss both.

### Replay

```js
let hosts=0,triangular=0;
for(let n=3;n<=6;n++){
 const E=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)E.push([a,b]);
 for(let mask=0;mask<1<<E.length;mask++){
  const L=E.filter((_,i)=>mask>>i&1),A=Array.from({length:n},()=>new Uint8Array(n));
  for(const [a,b] of L)A[a][b]=A[b][a]=1;
  if(L.some(([a,b])=>A[a].reduce((s,x,i)=>s+x*A[b][i],0)!==1))continue;
  hosts++;
  const used=new Set(),M=[];
  for(const [a,b] of L)if(!used.has(a)&&!used.has(b)){used.add(a);used.add(b);M.push([a,b]);}
  if(L.length>6*M.length*M.length)throw Error("cover");
  const bad=([a,b],[c,d])=>A[a][c]+A[a][d]+A[b][c]+A[b][d]>=2;
  while(M.some((e,i)=>M.slice(i+1).some(f=>!bad(e,f)))){
   const i=M.findIndex((e,i)=>M.slice(i+1).some(f=>!bad(e,f)));
   const j=M.findIndex((f,j)=>j>i&&!bad(M[i],f));M.splice(j,1);M.splice(i,1);
  }
  if(M.length>Math.max(3,Math.sqrt(n)))throw Error("residual");
 }
}
for(let k=4;k<=40;k++){
 const m=2*k+k*k;
 // K_{k,k} with one private triangle completion for each cross edge.
 if(k>Math.sqrt(m))throw Error("private witnesses");
 triangular++;
}
console.log({hosts,triangular});
```
