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

## Two independent scales for the full signed sharpness example

The seven-slot patch can itself be inflated by any odd factor ℓ, while preserving its weighted Gram. Write t for the alternating sign vector of length ℓ and sum −1, E for its alternating-order carousel, and retain D,s for the noncarousel seven-slot seed and its aligned signs. Replace each seed slot by E. Between slots i and j, use the skew-sign block D_ij t tᵀ, not a uniform block. The full alternating weight vector is σ_(i,u)=−s_i t_u. The ordinary row sums are zero: those of E are zero, and cross-block row sums are a scalar times those of D.

The weighted Gram again has off-diagonal entry −σ_(i,u)σ_(j,v). For columns in distinct blocks, rows in either marked block contribute zero by the column sums of E; all other blocks give the negative of the corresponding s-weighted Gram of D, times t_u t_v, before multiplying by the common minus in σ. For two different columns in block i, rows outside it give (1+s_i)t_u t_v, and the internal weighted Gram contributes −s_i t_u t_v, again before that common minus. Thus in both cases the same alternating weighted Gram as the order-7ℓ carousel is preserved. The diagonal follows from regular signs and Σσ=−1. In the base case D equals the aligned seven-slot carousel, this construction literally is the order-7ℓ carousel in alternating order.

The local cubic is supported on triples occupying three distinct inflated blocks. For distinct i,j,k and offsets u,v,w the new imbalance equals −t_u t_v t_w times the old one: rows within the three marked blocks vanish by the ordinary column sums of E, and the distant blocks contribute a factor Σt=−1. If two marks are in the same block, the exterior sum is the single opposite contact times t_u t_v t_w by the original column balance, which cancels the internal weighted Gram term. For three marks in one block the internal carousel tensor is zero and the cross-block sum vanishes by balance. Thus the inflated patch has exactly 8ℓ³ nonzero full signed coefficients.

Pack g such patches in the alternating order of the full carousel, n=7gℓ, taking g odd. All mixed coefficients still cancel by the main patch argument. The full test has probability 8gℓ³/binom(7gℓ,3)=Θ(g⁻²), uniformly in ℓ. The edit distance is Θ(gℓ²): resetting each patch uses O(ℓ²) edits; for the lower bound choose a forbidden four-set of the seed and lift it by choosing all four inner signs equal to −1. This gives at least (ℓ/2)⁴ forbidden four-sets in each patch, while one internal arc can hit at most O(ℓ²). Cross-patch edits cannot change any of those four-sets. The normalized distance is therefore Θ(g⁻¹), with **two freely varying scales**, and the detection exponent two remains sharp using the full integer read.
