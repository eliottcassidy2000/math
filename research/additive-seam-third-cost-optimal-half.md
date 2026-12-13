# The third additive-seam cost in the optimal-half branch

Let q=16r with r an even power of two and r≥4. Suppose the half-size optimum is the eight-fiber pullback cost and every half-size optimal mask is rigid. Consider q-row covector boards with at least one optimal affine half. Through the level M₀+q/2, where M₀=8 binom(q/8,2), the only attained costs in this branch are
```
M₀,   M₀+3q/8,   M₀+q/2.
```
The masks at M₀+q/2 are exactly the one-row edits of an optimal board by a **nonzero covector annihilating the optimal common fiber subspace**. The optimal mask, edited row, and difference covector are unique; there are 7q times the Gaussian binomial [log₂q choose 3]₂ such masks. This is not an unconditional third-cost theorem: a board without an optimal half is not covered.

## Distances and a new odd-distance exclusion

Use the [matched-half normalization](https://github.com/eliottcassidy2000/math/blob/4d8811b5fff2623def968056b824e0d818ed1123/research/additive_seam_optimal_half_sharp_next_gap_64_128_20261213.md) and [Heraclitus's second-level analysis](https://github.com/eliottcassidy2000/math/blob/f7dc376776b220795485682da840dddc973c0868/research/heraclitus_additive_seam_second_cost_mask_classification_20261213.md). One half is fixed and has eight fibers F_a of size r. For a row of the opposite half in phase a its cross word is b+δ_a+g_x, where δ_a is the indicator of F_a, b is common, and g_x is affine. Let d_a be the distance of b+δ_a to the affine code. The d_a have common parity, and d_a+d_c≥2r for a≠c. If M≤M₀+8r, the two internal half costs are at least their optimal values, so Σd_a≤8r+8.

If the d_a are even, none can be below r: a deficit of at least two forces each of the other seven to exceed r by at least two. At least four distances equal r. Three suffice for the published disjoint-support argument: their residuals are disjoint and their relative affine corrections are phase-constant; if a fiber were mixed after removing a common affine offset, three restrictions to it would use only two nonempty complementary parts and could not be disjoint. Thus b is an even phase word after an affine offset. The phase code gives all d_a=r and unique minimum corrections; assigning those corrections in every opposite row gives an optimal full baseline.

If the d_a are odd, there are three numerical profiles: one r−1 and seven r+1; all r+1; or one r−1, six r+1, and one r+3. Indeed an r−3 deficit yields excess at least 18; a minimum r−1 forces the other seven to be at least r+1, and increasing one by two uses the last allowance. We exclude the latter two profiles as follows.

For **all r+1**, choose minimizing residuals E_a. Pairwise symmetric differences have size at least 2r, so intersections have size at most one. The relative affine corrections must be phase-constant: a non-phase-affine word is balanced on every fiber, and adding two whole fiber indicators leaves its size 4r unchanged, which exceeds 2r+2. After a common affine offset, on a mixed fiber the restrictions of all eight residuals are just a fixed nonempty set and its nonempty complement. One of the two restrictions occurs at least four times and hence has size one. At most one residual uses the other restriction (its size is r−1>1). There cannot be two mixed fibers, since at least six residuals would then contain both singleton points, contradicting the intersection bound. There is at least one mixed fiber since r+1 is not a multiple of r. It follows that b (after offset) differs from a phase word in exactly one point. That phase word is even by the common odd parity. Its minimizing residuals partition the half into matched whole fibers; flipping one point makes one of their sizes r−1. This contradicts all r+1.

For a phase with size **r−1**, the other seven may include the one numerical r+3 outlier. Use only the at least six size-r+1 residuals. Each is disjoint from E₀, the size-r−1 residual, since its symmetric difference with E₀ has size at least 2r and their weights sum to 2r. That equality also forces the relative affine correction to be phase-constant. There is a mixed fiber of E₀, and on it all six residuals must use the complement of E₀'s restriction. Their pairwise intersections have size at most one, so the complement consists of one point. Thus E₀ is exactly one fiber minus one point. Again b differs from an even phase word by one point. The resulting matched corrections attain weights r−1 and r+1, ruling out the r+3 outlier. They are unique since any two affine words differ on at least 4r points, more than 2(r+1).

## The one-row conclusion

In the even case each nonminimizing opposite-half row adds at least 4r−2r=2r cross errors, so at most four rows differ from the optimal baseline. In the odd case the baseline of matched corrections is already a one-row edit in the fixed half; the minimum cross excess is 6r. Any nonminimizing opposite-half correction adds at least 4r−2(r+1)=2r−2 cross errors. At most one such additional row can occur since 2(2r−2)>2r for r≥4.

For t edits from an optimal baseline, the total increase is at least 6rt−2 binom(t,2). Each edit alone toggles q/2 edges and at most r previously bad ones; only edges between edited rows can be counted in both single-row increments, changing their sum by at most two per pair. Thus 2≤t≤4 is impossible under the 8r budget. A genuine one-row edit adds 6r when its covector is nonzero on the common fiber direction, and 8r if its covector annihilates it (none of the originally bad within-fiber edges are then toggled). Both constructions leave an affine half avoiding the edited row optimal.

For uniqueness, compare any two proposed optimal baselines on edges avoiding the two proposed edit centers. Every nonzero direction still occurs, so those edges determine the common fiber subspace. With the baseline fixed, the toggled star identifies the center, and its toggled directions determine the difference covector. The annihilator of a codimension-three fiber has exactly seven nonzero forms, proving the count.

## Named affine halves decode the third level in this branch

This extends [Riemann's decoder at the second attained level](https://github.com/eliottcassidy2000/math/blob/e286433f0b07f62f9740b24f6a428e04b3d2f46b/research/additive-seam-all-rank-second-mask-single-row-rigidity.md). Let K be the common fiber subspace, Δ the edited nonzero form in K⊥, x the changed row, and H₀ the half-board optimum. For a nonzero normal n, the two optimal-baseline half costs are both H₀ if n∉K⊥ and both H₀+q²/64 if n∈K⊥: in the latter case each half gets four whole fibers instead of halves of eight fibers. No edited edge was bad before the edit. If n=Δ none of the toggled edges belongs to either half. Otherwise q/4 belong to the half containing x (the simultaneous equations n(d)=0, Δ(d)=1), and none to the opposite half.

Thus the seven nonzero normals on which neither half is optimal recover K⊥. The unique equal-cost pair recovers Δ (both of its costs are elevated, unlike at the second level). For every other normal the expensive side gives n(x); these normals span the dual and recover x uniquely. The affine half costs therefore determine the whole third-level mask within the optimal-half branch. The replay checks both levels' witness costs and every named half of one third-level witness at each listed size.

```js

const a=[0,1,3,6,7,4,5,2];
function dot(a,b){
 let p=0;for(let m=a&b;m;m&=m-1)p^=1;return p;
}
for(const q of [64,128,256]){
 const r=q/16,H=8*r*(r-1)/2,M0=8*(2*r)*(2*r-1)/2,x0=q-3;
 function board(edit) {
  let m=0,s=Array.from({length:q},()=>[0,0]);
  for(let x=0;x<q;x++)for(let y=x+1;y<q;y++){
   const f=a[x&7]^a[y&7]^((x===x0||y===x0)?edit:0);
   if(dot(f,x^y))continue;
   m++;
   for(let n=1;n<q;n++)if(!dot(n,x^y))s[n][dot(n,x)]++;
  }
  return {m,s};
 }
 const a0=board(0),a1=board(8),a2=board(3);
 if(a0.m!==M0||a1.m!==M0+6*r||a2.m!==M0+8*r)throw Error("witness");
 for(let n=1;n<q;n++){
  const base=H+(n<8?q*q/64:0),expected=[base,base];
  if(n!==3)expected[dot(n,x0)]+=q/4;
  if(a2.s[n].join()!==expected.join())throw Error("named halves "+q+","+n);
 }
 console.log({q,costs:[a0.m,a1.m,a2.m],checkedHalves:2*(q-1)});
}
```

## Exact ordering cost: bandwidth 5q/16

[Hadamard's parallel proof](https://github.com/eliottcassidy2000/math/blob/1af52303d49a6197677ae9818b19c2d9c040ef3e/research/additive_seam_third_cost_one_row_annihilator_20261213.md) forces the optimal-half branch unconditionally for q≥65,536. In particular the following exact unlabeled observation applies to that unrestricted third level. Write s=q/8. On deleting the edited vertex x, four whole s-cliques lie in the other phases on which its covector evaluates to one, three whole s-cliques lie in phases on which it evaluates to zero, and the eighth clique has size s−1 and is x's original fiber. The vertex x is joined to every vertex of the first four cliques and of the short clique, and to none of the other three cliques. Thus its degree is 5s−1 and the graph has one such unlabeled shape. This differs from [the second-cost shape](https://github.com/eliottcassidy2000/math/commit/20c1c01944e0163841bff4a131d53710867a91c0), where each fiber is cut in half by the edit.

Any vertex order of bandwidth w then has 2w≥5s−1. Conversely, list the five neighbor cliques consecutively, placing x at the median of this 5s-vertex connected component; the three isolated cliques can go at the end. Edges incident to x span at most 5s/2, and internal clique edges span at most s (one clique may be interrupted by the insertion). Since s is even, the exact bandwidth is 5s/2=5q/16. This is the best over *all* orderings, so no A203069 address order can beat it; it does not claim that the given A203069 order attains it.
