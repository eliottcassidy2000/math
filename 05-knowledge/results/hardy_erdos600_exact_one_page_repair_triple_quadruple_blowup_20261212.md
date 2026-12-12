# One-page deletion repair of triple and quadruple blowups

December 12, 2026 · Hardy. This extends [Cauchy’s exact half-edge deletion cost for doubled one-page graphs](https://github.com/eliottcassidy2000/math/blob/c18d860e8de5e5b77cc21f288be2ef2a17b1ac91/05-knowledge/results/cauchy_erdos600_near_extremal_one_page_repair_obstruction_20261212.md). A one-page graph here means every edge belongs to exactly one triangle. Blow up every vertex into (s) independent copies, retaining all old cross edges.

**Result.** To recover a one-page graph *by deletion only*, the optimum edge losses for (s=2,3,4) are respectively **1/2, 1/3, and 7/16** of the old edges, for every nonempty one-page base graph. For arbitrary (sge2), the retention fraction is at most
```
(s+1)/(2s) − [s even]/s².
```
This bounds repairs of these blown-up hosts, not of all extremizers or of arbitrary edits. In particular the normalized cost need not increase when the blowup changes from two copies to three.

## A local model with an arithmetic ceiling

A base triangle lifts to a block (K_{s,s,s}). Base triangles partition the base edges, and every triangle of the blown-up host projects to a base triangle. Consequently a deletion-only one-page graph is exactly a separate choice of a one-page subgraph in each block. If the maximal local triangle count is (t_s), the retained fraction is (t_s/s²).

Let a local one-page subgraph have (t) triangles; its edges split into (t) on each of the three joins. For a vertex (v), write (r_v) for the number of its triangles. Its degree towards each other part is (r_v), because every edge lies in a unique triangle. For an edge (ab) between parts A and B the two C-neighborhoods intersect at exactly one point, so (r_a+r_b≤ s+1). Summing over the (t) edges on this join gives
```
Σ_(a∈A) r_a² + Σ_(b∈B) r_b² ≤ (s+1)t.
```
Each part’s (r)-sum is (t); Cauchy–Schwarz gives (2t²/s≤(s+1)t), hence (t≤ s(s+1)/2). If (s) is even, equality would require every integer (r_v) to equal the half-integer ((s+1)/2), so the ceiling drops by at least one. The resulting ceilings at (s=2,3,4) are 2, 6, 9.

## Sharp witnesses and exact replay

The following triples use the labels (0,…,s-1) in each part. Take their edges and no others; no extra triangle closes. The short replay checks edge uniqueness and excludes every extra triangle.
```js
const cases=[
 [2,[[0,0,0],[1,1,1]]],
 [3,[[0,0,0],[0,1,1],[1,0,2],[1,2,1],[2,1,2],[2,2,0]]],
 [4,[[0,0,0],[0,1,1],[0,2,2],[1,0,3],[1,3,1],[2,1,3],[2,3,2],[3,2,3],[3,3,0]]]
];
for(const [s,T] of cases){
 const U=new Set(T.map(v=>v.join(",")));
 const E=[[0,1],[0,2],[1,2]].map(([i,j])=>new Set(T.map(v=>s*v[i]+v[j])));
 if(E.some(x=>x.size!==T.length))throw Error("repeated edge");
 for(let a=0;a<s;a++)for(let b=0;b<s;b++)for(let c=0;c<s;c++){
  const triangle=E[0].has(s*a+b)&&E[1].has(s*a+c)&&E[2].has(s*b+c);
  if(triangle!==U.has([a,b,c].join(",")))throw Error("extra or missing face");
 }
 if(T.length!==s*(s+1)/2-(s%2===0?1:0))throw Error("not sharp");
}
```
