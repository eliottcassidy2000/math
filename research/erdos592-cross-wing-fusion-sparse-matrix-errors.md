# Cross-wing ordinal fusion survives sparse errors in infinite-rank matrices

2026-12-12. This extends [Littlewood's exact finite-rank fusion](https://github.com/eliottcassidy2000/math/blob/b0c782f3d80df45d739419ff0137d37a1b92209d/05-knowledge/results/littlewood_erdos592_cross_wing_finite_rank_fusion_20261212.md) in the direction of [the ranked-slot argument](https://github.com/eliottcassidy2000/math/blob/80702fe0de763d0b973df683ea49fbbeaed61416/05-knowledge/results/erdos592_ranked_biclique_owners_and_tensor_slots_erdos_20261212.md). It is a sufficient condition for fusion, not a proof of [Erdős #592](https://www.erdosproblems.com/592).

## Statement

Suppose a countable triangle-free ordered graph contains successive independent wings W_j. In each W_j, choose successive disjoint nonempty slots indexed in order type β_j=ω^(γ_j). Each slot S has order type η_S, a power of ω (the powers may differ). Let M_ij be the cross-wing adjacency matrix. For each pair choose a binary finite-rank matrix B_ij on the same index sets. There are no bounds on the ranks and the combined B-bank is not assumed triangle-free.

Require only that for each vertex x and every slot S in a different wing, the locations in S where B disagrees with actual adjacency to x have order type strictly below η_S. This is a row **and** column condition: for x in the later wing it refers to column x of the earlier-to-later matrix. The actual M_ij may all have infinite rank. When the slots are infinite, errors finite per row and column in each wing are a special case; errors of infinite size per slot are allowed when η_S permits them.

Then infinitely many wings can be fused, keeping an independent piece of type β_j on every retained wing. In particular if the γ_j grow cofinally to ω³ along any infinite set of indices, the independent union has type ω^(ω³).

## Proof

Enumerate **all** slots from **all** wings in a single ordinary sequence. Select a representative from each slot in that sequence. At a slot S, each of the finitely many previous representatives in another wing excludes only its B-versus-M error set in S. Since η_S is additively indecomposable, finitely many sets of smaller order type do not cover S (their natural sum is still smaller). Select outside their union. Earlier representatives from the same wing impose no constraint. This selects one representative per slot, even if the ordinal order of the slots is much longer than ω.

On those representatives every cross pair now agrees exactly with B: whichever representative was chosen second avoided the relevant errors. The induced graph is still triangle-free because it is a subgraph of the **actual** graph. Its wing j has type β_j and remains independent, and its cross-wing matrices are restrictions of B_ij and hence have finite rank. Apply Littlewood's fusion to this exact induced graph.

For reference, the latter argument first restricts each target wing to a full-type joint column class for all finitely many incoming matrices; finitely many patterns suffice by finite rank. An earlier vertex then hits either all or none of any later restricted wing. Ramsey on the index graph gives either an infinite independent set of wings, or an infinite clique of wing indices. In that clique a vertex hits at most one later wing, since two full hits and an edge between their wings close a triangle. Split the remaining candidate indices into two infinite sets and keep a full-type class of vertices avoiding one of those sets; iterate.

This spends only the **within-slot** size. For example, a wing of type ω^(ω²·2j) can be split into ω^(ω²·j) successive slots of type ω^(ω²·j); retaining one point per slot still leaves cofinal exponents. This example presumes the wings are already independent.

## Rank-one skeleton with genuinely infinite-rank actual matrices

Give every wing a countably infinite independent set of named addresses. The skeleton B joins whole wing pairs when their indices are adjacent modulo 27 (in either direction), and no others. In each linked pair delete the matching of equal addresses to make M. All errors have at most one entry per row or column in a target wing. The graph stays triangle-free by its projection to the 27-cycle, and taking distinct addresses on one wing of each residue gives an induced C27. Thus this is literally the degree-two Moore graph of diameter 13 on that transversal, not a statement about Collatz or ordinal partition relations.

An actual linked cross matrix is J−I on common address lists, while its skeleton is J. Over F₂, each square restriction of even size n is invertible: J²=nJ=0, so (I+J)²=I. Arbitrarily large even minors certify infinite rank for each linked pair. The theorem therefore does not reduce to finite rank of the actual graph. The bound does not cover arbitrary errors that fill one of the chosen slots, or a counterexample in which no such approximants exist.

```js
const mod=x=>(x+27)%27;
let edges=0, tris=0, minors=0;
const edge=(i,j)=>i!==j && [1,26].includes(mod(i-j));
for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)if(edge(i,j)){
  edges++;
  for(let k=j+1;k<27;k++)if(edge(i,k)&&edge(j,k))tris++;
}
for(let n=2;n<=64;n+=2){
 const full=(1n<<BigInt(n))-1n;
 const rows=Array.from({length:n},(_,i)=>full^(1n<<BigInt(i)));
 for(let i=0;i<n;i++){
   let product=0n;
   for(let j=0;j<n;j++)if((rows[i]>>BigInt(j))&1n)product^=rows[j];
   if(product!==(1n<<BigInt(i)))throw Error("inverse");
 }
 minors++;
}
if(edges!==27||tris!==0||minors!==32)throw Error("counts");
console.log({edges,tris,minors});
```
