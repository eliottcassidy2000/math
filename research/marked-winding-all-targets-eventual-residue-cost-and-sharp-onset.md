# All winding targets have an exact eventual residue price on a path bundle

The [sharp quarter bound for winding one](https://github.com/eliottcassidy2000/math/blob/e0117ad9313cdf2da4c74076d79a4e554d5b0fbe/research/littlewood-marked-winding-quarter-bound-parallel-path-bundles.md) concerns the first target. For a saturated two-terminal bundle, the whole function L(k) of physical repair cost at positive target k is eventually affine on residue classes, and the first exact point on each class has a finite quotient test. The onset can be quadratic in the maximum simple-ring winding even in a theta graph.

## Exact reduction and finite quotient

Each oriented pair of paths gives a ring with signed winding w and cost l equal to the sum of their two lengths. A circulation of any prescribed winding can be decomposed into these rings by matching positive and negative path multiplicities; the decomposition preserves the absolute path cost. Conversely any sequence of such rings gives a closed walk through the common terminal at its listed cost. Thus L(k) is exactly the minimum cost of a signed word from this ring alphabet with winding sum k. This reduction uses the absence of a connector toll in the bundle.

Choose a positive ring (a,c) minimizing cost per unit c/a. For a ring (w,l) define its nonnegative integer reduced cost a l−c w. Build the directed residue graph modulo a with these edge costs. Saturation makes it connected. For each residue r let D_r be its shortest reduced cost from 0, and let S_r be the smallest *signed integer winding* of any word attaining D_r on that residue. To compute S_r, minimize winding as the secondary objective on shortest-cost paths. Both minima are realized on a simple path: a positive-reduced-cost loop would contradict optimality, and a zero-reduced-cost loop has positive winding because its physical cost is positive. Removing the latter improves the tie-breaker. In particular |S_r| <= (a−1) W where W is the maximum absolute ring winding.

Now for k congruent to r modulo a,
```
L(k) >= (c k + D_r)/a,
with equality exactly when k >= S_r.
```
Every word has reduced cost at least D_r, and equality forces its winding to be no smaller than S_r. Conversely append (k−S_r)/a copies of the optimal ring to a minimizing path when that integer is nonnegative. This proves both the eventual law and the exact onset per residue. The winding is not determined by the residue price alone; the signed secondary lift is needed. Reversing walks gives the corresponding negative-target law.

## The onset can be quadratic even with three paths

Use a length-one zero-step edge, and paths of purely positive carry with winding a and a−1 and lengths Ma and M(a−1), for a>=3. Their pair differences also give a signed unit ring. The cheapest slope is c/a=(Ma+1)/a. The positive a-ring has reduced cost zero; the positive (a−1)-ring has reduced cost one. Every other signed ring has reduced cost greater than a−1, including the short-winding ring between the two long positive paths (positive unit reduced cost 2Ma(a−1)−1). To reach residue 1 at minimal reduced cost therefore takes exactly a−1 uses of the (a−1)-ring. Hence
```
D_1 = a−1,     S_1 = (a−1)^2.
```
The eventual line on k≡1 mod a first becomes exact at that quadratic target. The maximum ring winding is a, so this approaches the universal onset bound (a−1)W. A short unit ring exists all along; what takes so long is reaching the *optimal asymptotic slope* at the marked residue, not producing a unit repair.

This is a marked-clock comparison, not a cross-prime claim. In the language of exact cutoffs, the residue shortest path is a lower-bound receipt and S_r is the first realizable integer representative.
