# Exact frozen ranks at every one-bit boundary hole

Let P=2^d, d≥3, and mark only (P−1−2^j,0) negative. Split source indices at the seam between bits j and j+1. Let L and H be their low and high Hamming weights, with h=d−j−1 high bits.

For 0≤j≤d−3, the full quotient gives exactly the even masks within each L-class of the interior, rank P−j−4. The two-source menu alone has rank P−(j+2)(h+1). Exactly (j+2)h−2 additional masks are necessary, and four-source masks attain it. For j=d−2 the full rank is P−2d, with separate (L,H) parity; at j=d−1 the positive rank P−d−1 is unchanged. These include the [penultimate sign and the top-bit obstruction](https://github.com/eliottcassidy2000/math/blob/4d1e3ca8e8c082604d03936d3f862c49e98e83cd/research/gilbreath-boundary-sign-two-pool-and-top-bit-seams.md), and sharpen the [one-bit exclusion in the placement census](https://github.com/eliottcassidy2000/math/blob/b147535abec22462daf8a9d9764228c21a3bdedc/research/littlewood-gilbreath-single-negative-rank-placement-census.md). Exact GF(2) ranks were checked at widths 8 through 256.

## Subtraction gives the obstruction

For gate (u,i), let n=P−1−u. An invisible gate has i sharing a bit with u, and its activation flips exactly when i is a submask of n−2^j (negative values fail). If bit j of n is set, this cannot flip an invisible gate. Otherwise subtraction borrows from the first set bit t>j, turns bits j,…,t−1 on and bit t off. To flip, i must use at least one newly available bit. The lowest such bit a starts the unique unsigned borrow chain, ending at t, since i uses no forbidden bits outside the interval. The flip deletes a one-carry row if a=t−1; it adds a row if a<t−1.

The positive one-carry rows are unions of adjacent swaps at their carry position. All swaps across the seam (a=j, t=j+1) are deleted; any other surviving row preserves L. Each added row has t≥j+2 and u contains bit j+1. In its incoming mask, pair submasks of u by toggling that bit. The two source indices differ by 2^(j+1), hence have the same L. This proves the upper bound, with endpoints untouchable as usual. At j=d−2 no new row is possible; at j=d−1 no invisible row changes.

Taking u=2^b gives all individual adjacent swap vectors for b≠j, since then n has bit j set, and none for b=j. These are every possible two-source row: new rows must have at least two bits in u. Thus the two-source rows connect exactly each (L,H)-class, including the endpoint singletons, and give the stated two-source rank. At j=d−2 they already span all surviving rows.

## Four-source rows saturate the upper bound

For j≤d−3 choose u=3·2^j. Write i=r+2^j(1+8k) or i=r+2^j(3+8k), where 0≤r<2^j and 0≤k<2^(h−2). Both have two carries starting at j and ending at j+2, so they become active. Put w=wt(r), b=wt(k). Modulo the two-source span the first row joins H=b to H=b+1 at L=w+1; the second joins H=b+1 to H=b+2 at L=w. The other two entries of each row lie in a single (L,H)-class and cancel there. These assertions follow by expanding the four indices i, i+2^j, i+2^(j+1), i+3·2^j.

Thus at 1≤L≤j we have a full path H=0,…,h, and at L=0 and L=j+1 the paths omit just the respective endpoint H=0 or H=h. Choosing one gate per path edge costs jh+2(h−1)=(j+2)h−2, the rank deficit. This proves the exact rank and completion cost.

These counts are ranks and fixed span-completion costs of frozen transport, not one-lie query complexities and not assertions about prime-gap occurrence.
