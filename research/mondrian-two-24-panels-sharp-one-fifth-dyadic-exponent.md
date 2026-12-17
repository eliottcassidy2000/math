# The two-panel Mondrian dyadic exponent is asymptotically N/5 at prime counts

Write d_N for the least v₂(L) of an integer square side clearing a perfect equal-area tiling in the full-cut grammar with two copies of the marked 24-tile panel. [Euler's lower bound](https://github.com/eliottcassidy2000/math/blob/fd2b23a4a3dd2aba980d795a3117204e7cb869a6/research/mondrian-two-panel-dyadic-clearing-cost.md) gives d_N≥(N−48)/5−O(log N). This is sharp in its leading term: along **all sufficiently large prime counts** N,

    d_N = N/5 + o(N).

The proof builds an actual collision-free geometry with the desired dyadic cost; it is not an optimum of a relaxed valuation ledger.

## Two different primes protect two different collisions

Take odd primes q≥29 and N>2q−1. Put a=q−2, b=q+1, m=a+b=2q−1 and k=N−m (positive and even). From each native panel extend an alternating vertical-first strip spine, to a tiles and b tiles respectively. Join these two arms **horizontally**. Extend that junction by k more alternating vertical-first strips. Work throughout with exact rational geometry, preserving equal area.

1. **Inside each arm.** Use raw width W=1 and height 24 initially, so the area of each tile is one. A vertical strip at even j has width W/j, and updates W to W(j+1)/j. Its vertical-strip widths strictly decrease over time since the raw height increases at every horizontal cut. Raw widths of horizontal strips strictly increase, start above 1, and thus cannot hit a panel width or a vertical strip. No vertical strip hits a native width: the first is 1/24, strictly below the minimum native width 1/21, and later ones are narrower.
2. **Between the arms.** Normalize each arm's width to 1 before the horizontal join. The a-arm widths are q-integral: all cuts use counts below q and the source denominators are q-units. All widths in the b-arm just after its last vertical cut (q−1 → q) have valuation −1 at q. Before that cut they are q-units, and the old widths multiply by (q−1)/q while the new width is 1/q. Its final horizontal cut adds only width 1. The a-arm ended with a vertical cut, so it has no width 1. Thus every cross-arm width equality is excluded.
3. **Across the outer spine.** Give the junction raw width 1 and height m. Every inherited normalized width is at least 1/b. To see this for an arm of j tiles (j=a or b), a vertical strip's raw width is at least the reciprocal of its final raw height, giving normalized width at least 1/j; a horizontal strip has raw width ≥1. For native widths, the final raw width is at most sqrt(j/23): use (i+1)/i ≤ sqrt((i+1)/(i−1)) for the even vertical steps i=24,26,... and telescope. Hence a native normalized width is at least sqrt(23/j)/21 ≥1/j for j≥24. Outer vertical widths start at 1/m<1/b and strictly decrease. Outer horizontal widths start above 1 and strictly increase. Hence no equal widths anywhere.
4. **Rotation and nonsquareness.** The last outer cut is horizontal, so no vertical cut at any stage has denominator N. The source denominators lack N also. Every final normalized width is N-integral. A rotated coincidence, including a square, would have product 1/N: impossible at the final prime N. Clearing denominators now gives a perfect integer square.

## Valuation bound

In each inner spine, vertical normalized changes on previously present widths are i/(i+1) for even i. Their v₂ values are positive and sum to j−24+O(log j), by the digit-sum formula for consecutive factorial valuations. New vertical widths have odd denominator and new horizontal widths are 1, so all retained inner valuations are between −O(1) and b+O(log N). The horizontal junction preserves them. In the outer spine the vertical steps are at odd counts; their total normalized v₂ change is −k+O(log N), and the outer strips themselves have valuations between −k−O(log N) and 0. Since N is odd, heights negate width valuations. Therefore the construction has

    v₂(L) ≤ max(k,b−k)+O(log N)
          = max(N−2q+1,3q−N)+O(log N).

The [prime number theorem](https://terrytao.wordpress.com/2021/02/12/246b-notes-4-the-riemann-zeta-function-and-the-prime-number-theorem/) gives a prime q=(2/5+o(1))N for every sufficiently large N by comparing π at nearby fixed relative endpoints. Thus the two terms balance at N/5+o(N); use the lower bound above along prime N. This proves sharpness of the dyadic exponent only; the odd part of L and the same asymptotic at composite counts are not covered.

## Exact spot checks

Using the widths in the [coordinate replay](https://github.com/eliottcassidy2000/math/blob/2ed8ba1af416883384c00f5a7983ae5ae952598a/research/mondrian-24-two-copy-obstruction-and-single-strip-square-repair.md), apply the normalized vertical update w↦jw/(j+1), appending 1/(j+1); concatenate width 1 at a horizontal cut. Check distinct widths and no product 1/N. The resulting v₂(L), not claimed pointwise optimal, was:

```
q N k v2(L)
29 71 14 18
41 103 22 20
101 251 50 47
199 499 102 100
401 1009 208 205
1009 2521 504 504
```

Three archive transfers: the [marked lattice](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) asks for a common normalization before comparing valuations; the [Golay centroid dictionary](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) distinguishes a location mark from the aggregate count; the [two-axis Mondrian forests](https://github.com/eliottcassidy2000/math/commit/f87f25f0793063659dfacd23d5cc5ba448048069) keep one side's relation from substituting for the other. Here q protects the internal oriented join and N protects the final inverse-width join. Neither prime replaces the real inequalities separating the outer strips.