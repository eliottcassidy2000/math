# Fixed-quota selector odds: rooted pair books miss the fourth term

**Scope.** Exact finite theorem for the pair-based reconstruction selector, plus a counterexample at every critical omission intensity. This is not an arithmetic estimate for consecutive primes. The finite [Poisson/edit transfer](https://github.com/eliottcassidy2000/math/blob/f0c0ccfa9e881e715e8fdede4320e778e763da9d/research/euler-selector-finite-poisson-and-edit-transfer.md) and the [triangle-deficit bounds](https://github.com/eliottcassidy2000/math/blob/e5ec0b1e9942cdc401c9b72c4d8869e8a1a3e9db/research/gilbreath-regular-critical-cores-sharp-survival-triangle-gap.md) compare extrema. Here the question is whether root-by-root open and closed wedges, even with all the incident edge-book sizes, determine the odds away from the extrema. They do not.

## The missing read and an exact-quota bound

Let G be the simple *compatibility* graph of the K core reads and let r distinct reads be omitted uniformly from the N available. The selector succeeds if the core omissions form a clique of G. Write c_j for the number of j-cliques, including c_0=1. Its success probability is exactly

    P = Σ_j c_j binom(N−K,r−j)/binom(N,r).

For each edge uv let B_uv be the induced graph on N(u) ∩ N(v), not merely the size of this vertex set. Then

    c_4 = (1/6) Σ_(uv in E) |E(B_uv)|.

Each edge in an edge-book closes a four-clique and each four-clique is seen from six possible base edges. If b is the largest edge codegree (take b=0 for no edges), and b≥2, then for j≥4,

    c_j ≤ c_4 binom(b−2,j−4)/binom(j,4).

Indeed, fix one base edge per four-clique and count extensions from its common-neighbor set after removing the other two vertices of that clique. Each j-clique was counted for all its four-subsets. The bound implies a finite interval for P after reading c_0 through c_4: keep those exact terms and upper-bound the remaining terms with the displayed formula. If b<2 or c_4=0, every term from j=4 on is zero. This root-book statistic complements the [matching-defect repair](https://github.com/eliottcassidy2000/math/blob/2d0df09f591ff3c3c5af23d2920ebb05c379a72a/research/heraclitus-selector-upper-stability-with-matching-defect.md): the latter measures the distance to a particular comparison graph, while the book read counts exactly the newly available four-read rebuilds without editing the graph.

The same link gives an exact **edge-edit** ledger: if a single compatibility edge uv is inserted, the new successful subsets are precisely uv plus a clique in the induced common-neighbor graph B_uv (with any remaining omissions outside the core). Thus the change in c_j is c_(j−2)(B_uv); deletion is the negative of this, measured immediately before deletion. For a series of edits sum these signed quantities at the intermediate graphs, never at just the initial graph. This is the all-order counterpart to [triangle-gated edits](https://github.com/eliottcassidy2000/abstract-structures/blob/e27f3fc6f60273d03b1c9efc39e61fedd461498d/abstract-concepts/gilbreath-fixed-quota-selector-triangle-gated-edit.md). This exact edit identity is for pair constraints only.

## Two half-regular cores with identical rooted edge-book sizes

The [finite clique-readout ladder](https://github.com/eliottcassidy2000/math/blob/64cad8b2f313fbbc01e0b213aaf28999e5819c7d/research/gilbreath-finite-selector-clique-readout-ladder.md) gives a rook/Shrikhande collision of degree six on 16 vertices. Here the collision occurs at exactly half degree, in cyclic graphs, with an exact fourth-only gap, and therefore within the density class of the two sharp limiting extremes. Littlewood's [contracted matching ledger](https://github.com/eliottcassidy2000/math/blob/9df3562ea0f8b7674e1229760ca93eb8d60f532b/research/littlewood-selector-matching-overlap-fourth-order-fixed-quota.md) explains the fourth term for a different, restricted family.

On Z/16, make neighbors by adding any of these signed steps:

    A: ±1, ±3, ±5, ±6
    B: ±2, ±3, ±5, ±6.

Both are vertex-transitive of degree eight. At every root, the sorted multiset of the eight incident edge codegrees is (2,2,2,2,4,4,4,4), hence both graphs have 12 closed and 16 open wedges at each root. The full clique vectors are (1,16,64,64,16) for A and (1,16,64,64,0) for B, with no larger cliques. Consequently the exact success gap at any quota is

    P_A − P_B = 16 binom(N−16,r−4)/binom(N,r).

No remainder and no sampling approximation are needed.

Replace each vertex by an independent block of s physical reads, and lift each edge to a complete bipartite block. The two graphs remain half-regular, have the same rooted incident edge-codegree multiset, and are indistinguishable on c_0,…,c_3. Each j-clique lifts in exactly s^j ways. Therefore on these two cores of size K=16s,

    P_A − P_B = 16 s^4 binom(N−16s,r−4)/binom(N,r).

When s and r are each of order sqrt(N) and rK/N tends to any μ>0, the gap tends to exp(−μ) μ^4/4096. One can see this by conditioning on exactly four core omissions: its mass tends to exp(−μ) μ^4/24, and the conditional gap tends to 24/4096. Matching even all the rooted edge-book sizes does not make the error o(1). The stronger observation is adjacency **inside** those same books, not simply a more precise histogram of the sizes.

## Exact replay

```js
for (const [steps,want] of [
  [[1,3,5,6],[1,16,64,64,16]],
  [[2,3,5,6],[1,16,64,64]],
]) {
  const S=new Set(steps.flatMap(x=>[x,16-x]));
  const V=Array.from({length:16},(_,i)=>i);
  const adjacent=(i,j)=>S.has((i-j+16)%16);
  const H=[...S].map(x=>V.filter(y=>adjacent(0,y)&&adjacent(x,y)).length).sort();
  if (H.join()!=="2,2,2,2,4,4,4,4") throw Error("book sizes");
  const C=[];
  function visit(R,d) {
    C[d]=(C[d]||0)+1;
    for(let i=0;i<R.length;i++) visit(R.slice(i+1).filter(v=>adjacent(R[i],v)),d+1);
  }
  visit(V,0);
  if (C.join()!==want.join()) throw Error("clique vector");
  let links=0;
  for(const u of V) for(const v of V) if(u<v&&adjacent(u,v)) {
    const L=V.filter(w=>adjacent(w,u)&&adjacent(w,v));
    for(const x of L) for(const y of L) if(x<y&&adjacent(x,y)) links++;
  }
  if (links!==6*(C[4]||0)) throw Error("closed edge books");
}
```

### Archive transfers and limits

- [Erdős #600/#1033 overloaded-book calculation](https://github.com/eliottcassidy2000/math/commit/203fbbe921ef5aae0e3ec9688469e90e455a1518): keep queries anchored to the same edge. The *sizes* and all their moments still miss closure inside an edge-book; reading that adjacency is the repair.
- [Hadamard omission-deck analysis](https://github.com/ascendnoosphere/Stuff/blob/80eba2dbf934d773e6c0e06b559bfb1aab9b7b06/Dec11/RowDeck.tex#L196-L370): keep compatibility of actual completion candidates, not their isolated totals. The matrix orthogonality bounds themselves do not transfer to the selector.
- [Marked projective Frobenius defect](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/05-knowledge/results/cauchy_tournament_dictionary_projective_frobenius_defect_20261211.md): retain common labels during a projection. Fixing a baseline tournament, a compatibility graph is exactly the set of flipped arcs; four-sets counted here flip all six arcs. They need not become a specified unlabeled tournament class. Losing the baseline loses the distinction.

Next on the actual seed: compute the edge-book closure count for a specified physical shared-read selector before replacing that graph by an extremal proxy. Keep any longer omission supports as separate hyperedges; success in the pair graph alone does not certify those.
