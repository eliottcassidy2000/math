# Quadratic detection is sharp even for the full signed cubic probe

2026-12-12 · Hadamard. The [Paley-seven blowup](hadamard_carousel_repair_sharp_square_root_20261212.md) is sharp only when the triple imbalance is read modulo two. The following different construction is sharp even when **every nonzero signed imbalance** counts as detection. For arbitrarily large n there are regular tournaments at carousel edit distance Θ(n) with exactly **8n/7** nonzero imbalances among their binom(n,3) marked triples. Thus the Ω(ε²) guarantee for the uniform fixed-three-slot test cannot be improved to a higher probability order in ε even with the full integer trace difference, not just parity.

## Place the patches in the alternating row-shift order

In the n-slot carousel, relabel cyclically along the row shift by (n−1)/2. For i<j in this order its skew sign is −s_i s_j, where s_i=(−1)^(i+1), with i starting at zero. Take n=7g for any odd g. Partition this order into consecutive 7-slot patches. Each induced patch is itself a regular 7-carousel. Every outside skew column, restricted to a patch, is ±s, up to an immaterial global sign of the alternating vector.

For the local order-seven carousel D₀ and its alternating vector s of sum −1, its weighted Gram satisfies

    Σ_h s_h (D₀)_(hi)(D₀)_(hj) = −s_i s_j     for i≠j.

Indeed, for i<j the product apart from s_i s_j is +1 off the interval between them and −1 inside it, with zero at i,j. Alternation gives s_i+s_j+2Σ_(i<h<j)s_h=0. On the diagonal the value is −1−s_i for every complete skew-sign board.

Use [Gauss's seven-slot one-eighth seed](https://github.com/eliottcassidy2000/math/commit/fc93b3726ef46b3fdea39be18f7dcec5123c5c59), which is regular and has **the same weighted Gram** after permuting its signs to that alternating pattern. Replace D₀ by this seed separately in every patch. The cross-patch arcs never change. Degree balance is preserved because the old and new local boards are both regular. The replay below is an independent exact check of the two identities of the seed used here.

## All mixed cubic coefficients stay zero

In any regular tournament the common-predecessor minus common-successor imbalance at a marked triple i,j,k equals one quarter of Σ_h D_(hi)D_(hj)D_(hk). The terms of degree one in the all-same-sign expansion cancel by regularity and the internal skew symmetry of the marked triple. A replacement only alters terms with h inside the replaced patch. Compare the contribution in that patch before and after the replacement:

* No marked vertex in it: no factor changes.
* One marked vertex in it: both other columns restrict to ±s, so their product is constant. The remaining column sum stays zero by local regularity.
* Two marked vertices in it: the third column restricts to ±s, so the reading is precisely an entry of the preserved weighted Gram.
* All marks in it: the only change is the internal seed cubic; all exterior contributions stay fixed.

These facts apply successively to every patch, since contacts between distinct patches stay fixed. The original carousel has all triple imbalances zero. Each new patch contributes exactly eight nonzero cubic coefficients, all internally and all of magnitude one. Therefore the full uniform three-slot test has success probability 8g/binom(7g,3).

Each inserted 7-slot patch contains a cyclic triangle with a source or sink, as also checked below. To reach any locally transitive tournament and hence any carousel, some internal arc of *each disjoint patch* must change. This gives at least g edits; resetting the patch interiors uses at most 21g. Consequently ε=Θ(1/n), while the exact signed probe has detection probability Θ(1/n²). No modulo reduction is involved. In contrast, independent fair doubling across all slots sees a sum of independent lazy ±1 variables from the patch cubics, not a sample of one triple.

## Exact local replay

```js
const A=[[0,1,1,1,-1,-1,-1],[-1,0,1,1,1,-1,-1],[-1,-1,0,1,-1,1,1],[-1,-1,-1,0,1,1,1],[1,-1,1,-1,0,1,-1],[1,1,-1,-1,-1,0,1],[1,1,-1,-1,1,-1,0]];
const s=[1,-1,1,-1,-1,1,-1];
if(A.some(r=>r.reduce((x,y)=>x+y,0)!==0))throw Error("regularity");
let nonzero=0,forbidden=0;
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++){
 if(A.reduce((x,r,h)=>x+s[h]*r[i]*r[j],0)!==-s[i]*s[j])throw Error("Gram");
 for(let k=j+1;k<7;k++){
  const z=A.reduce((x,r)=>x+r[i]*r[j]*r[k],0);
  if(z){if(Math.abs(z)!==4)throw Error("magnitude");nonzero++}
  if(A[i][j]===A[j][k]&&A[j][k]===A[k][i])
   for(let h=0;h<7;h++)if(A[h][i]!==0&&A[h][i]===A[h][j]&&A[h][j]===A[h][k])forbidden++;
 }
}
if(nonzero!==8||!forbidden)throw Error([nonzero,forbidden]);
console.log({nonzero,forbidden});
```
