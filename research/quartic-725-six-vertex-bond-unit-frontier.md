# Exact six-vertex graph frontier over the discriminant-725 quartic

A connected simple graph on at most six vertices admits signed integral bond-unit charges over K=Q(t), t⁴−t³−3t²+t+1=0, **unless it is K₆ or K₆ with one edge deleted**. This concerns one fixed quartic and does not require positivity or Frobenius lifts.

## Two maximal allowed graphs

Every six-vertex graph with at least two missing edges is a spanning subgraph, up to labels, of one of two graphs: K₆ missing an adjacent pair or K₆ missing a disjoint pair. If charges work on a graph, the same charges work on its connected spanning subgraphs: both shores of any surviving bond were already connected in the original graph.

The following vectors are in the basis (1,t,t²,t³). All lists sum to zero, and their bond sums can be checked directly by norms ±1. All cross edges between A and B are present.

| Missing edges | A charges | B charges | Within A | Within B |
|---|---|---|---|---|
| adjacent pair | (1,0,0,0), (−10,12,7,−5), (−3,2,2,−1) | (8,−9,−6,4), (8,−9,−6,4), (−4,4,3,−2) | triangle | only edge 0–2 |
| disjoint pair | (1,0,0,0), (0,1,1,−1) | (0,−1,−2,1), (−1,−2,1,0), (0,1,0,0), (0,1,0,0) | independent | diamond missing 2–3 |

We use [Euler's exact two-hub atlas](https://github.com/eliottcassidy2000/math/blob/6c77022b750c04de17db521d22474e637b25399f/research/quartic-725-two-hub-augmentation-atlas.md) for the upper obstruction: K₂,₄ with independent hubs cannot have all six leaf edges. That graph is exactly K₆ minus an edge, and if K₆ worked it would work after deleting the edge. This exclusion uses the [complete exceptional-unit menu](https://github.com/eliottcassidy2000/math/blob/d9b4a13ca66fd6b41e82349c8a2013ec7fdc2356/research/lenstra-discriminant-725-exact-ten-and-affine-packs.md). The atlas also supplies K₅ and hence every connected graph of smaller order (or use a five-vertex contraction of a missing-edge-pair example).

## Standalone witness verifier

```js
const rows=[
 [[[1,0,0,0],[-10,12,7,-5],[-3,2,2,-1]],
  [[8,-9,-6,4],[8,-9,-6,4],[-4,4,3,-2]],
  [[0,1],[0,2],[1,2]],[[0,2]]],
 [[[1,0,0,0],[0,1,1,-1]],
  [[0,-1,-2,1],[-1,-2,1,0],[0,1,0,0],[0,1,0,0]],
  [],[[0,1],[0,2],[0,3],[1,2],[1,3]]]
];
const sh=([a,b,c,d])=>[-d,a-d,b+3n*d,c+d];
const det=M=>M.length===1?M[0][0]:M[0].reduce((s,v,i)=>
 s+BigInt((-1)**i)*v*det(M.slice(1).map(r=>r.filter((_,j)=>i!==j))),0n);
for(const [A,B,EA,EB] of rows){
 const V=[...A,...B].map(x=>x.map(BigInt)), Adj=Array(6).fill(0);
 function e(i,j){Adj[i]|=1<<j;Adj[j]|=1<<i;}
 for(let i=0;i<A.length;i++)for(let j=A.length;j<6;j++)e(i,j);
 for(const [i,j] of EA)e(i,j);
 for(const [i,j] of EB)e(i+A.length,j+A.length);
 function con(m){let seen=m&-m,q=seen;while(q){
  const z=q&-q;q^=z;const h=Adj[31-Math.clz32(z)]&m&~seen;seen|=h;q|=h;
 }return seen===m;}
 function sum(m){return V.reduce((s,v,i)=>s.map((x,j)=>x+(m>>i&1?v[j]:0n)),[0n,0n,0n,0n]);}
 if(sum(63).some(x=>x))throw Error("balance");
 for(let m=1;m<32;m++)if(con(m)&&con(63^m)){
  const v=sum(m),w=sh(v),u=sh(w),n=det([v,w,u,sh(u)]);
  if(n!==1n&&n!==-1n)throw Error("bond "+m);
 }
}
```

The path toward the adjacent-missing witness came from the [two-shore pure-subset classification](https://github.com/eliottcassidy2000/math/blob/eda04f11da959dbcd8e9be244b6c7fc9f6072ef9/research/quartic-725-k34-path-augmentation-classification.md): relabel the bond tests only after marking which subsets became connected. The [K5/K6 cyclotomic comparison](https://github.com/eliottcassidy2000/math/blob/682098d1421195bb6dc184045bb5e2b7512840e6/research/complete-graph-cyclotomic-mononomial-k5-k6.md) supplies a different edge-versus-coefficient obstruction; it would not by itself exclude arbitrary charges here. This is an exact finite graph frontier, not an obstruction to K₆ in every number field.
