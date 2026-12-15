# Count every minimal shared-order obstruction in a width-two rail

The [width-two obstruction](https://github.com/eliottcassidy2000/math/blob/73d791e1ed84fbf1cee3e19be4fb7bf7e59f7d8f/research/fermat-rail-width-two-unbounded-order-obstruction.md) and [sharp maximal size](https://github.com/eliottcassidy2000/math/blob/2753bd2dde7412df2860ae54d2484df68ea64fa0/research/fermat-width-two-rail-exact-helly-number.md) extend to a census of all inclusion-minimal forbidden-site sets. On columns 0,1,2 and heights 0,…,b, with the external start and end sites not allowed to be rejected, the number is exactly
```
binom(b+2,3) + b² + 1.
```
It is a count of marked cut shapes, not of choices of primes or actual integer-square paths.

Any monotone path is specified by its two crossing heights 0≤u≤v≤b; in the middle column it visits exactly [u,v]. At most one site in each outside column can occur in a minimal cut: only the lowest rejected site in column 0 and the highest rejected site in column 2 can affect a path. Denote their heights by α and β, using α=b+1 and β=−1 for the missing sites. The path avoids both iff u<α and v>β.

**Type I: β+1≤α−1.** Every singleton middle interval [j,j] with j∈[β+1,α−1] is feasible, so every such site is necessary. That entire middle interval meets every feasible [u,v]; hence no other middle site can be present. Each finite outside blocker is essential: if the left blocker is removed, enter the middle column at α and finish to its right in height; if the right blocker is removed, exit at β after staying below the middle block. This gives exactly one cut per permitted α,β. For α=1,…,b+1 there are α permitted values of β, so there are (b+1)(b+2)/2 such cuts.

**Type II: α≤β+1.** Here both outside blockers are finite. Every feasible middle interval contains [α−1,β+1], which itself is feasible. Therefore exactly one site j in that core suffices for the middle; it is necessary to include at least one, and minimality forbids a second. The outside blockers are both essential precisely when j is not a top or bottom endpoint of the middle column. Indeed removal of the left blocker allows a bypass only by entering above j, and removal of the right only by exiting below j. Thus
```
1 ≤ j ≤ b−1,  1 ≤ α ≤ j+1,  j−1 ≤ β ≤ b−1,  α≤β+1.
```
For fixed j the last inequality discards just the corner (α,β)=(j+1,j−1), giving (j+1)(b−j+1)−1 possibilities. Summing gives binom(b+3,3)−3b−1 for b≥1; type I plus type II simplifies to the stated formula. For b=0 the only internal site is (1,0), agreeing with the formula.

For b≥3 exactly **four** maximal cuts have b+1 sites. They are the full middle column; the middle column with its top site replaced by (0,b); with its bottom replaced by (2,0); or with both replacements. All type-II cuts have size three. Type-I cuts with one outside blocker have sizes 2,…,b+1, two at each size. With both outside blockers there are b−s+2 type-I cuts of size s for 3≤s≤b+1. The [local prime mask transfer](https://github.com/eliottcassidy2000/math/blob/18ff66a316a36fcf26ebcbe31c7ebbf18ff4f3ff/research/heraclitus_mixed_rail_all_orderings_square_density_20261215.md) can assign one prime per site to each of these cut shapes for fixed b. That is a local CRT statement; it imposes no existence of a rail point giving an integer square simultaneously in all charts.
