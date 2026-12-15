# Every angular singleton has an exact support threshold

For B=∏ C_(p^a_i), |B|=p^n, use the angular map X_η with character marks as rows and weights at the rows, as in the [order-p supported seam](https://github.com/eliottcassidy2000/math/blob/6aab287230dac60997f7d25727eef57e201fa9b7/research/scalar-angular-order-p-supported-seam.md). In **every** conductor layer, the least allowed coefficient variation confined to a character mark D is p^s times a unit, with

    s=n−1−t(D),   t(D)=min_i v_p(λ_i) over its nonzero coordinates.

Here λ is a generator of D in the dual coordinates Z/p^(a_i); use infinite valuation on zero coordinates. Equivalently t is the largest t such that D is contained in p^t times the dual group. No entry of η affects this threshold, as its nonzero values are units.

## Proof

By [reciprocal duality](https://github.com/eliottcassidy2000/math/blob/877ea21d7eda40e68b046ec22bf1e75362fef343/research/scalar-angular-incidence-reciprocal-smith-duality.md), x times the coordinate vector at D is in the image iff every reciprocal entry in its column, multiplied by x, belongs to p^(n−1)Z_p. A reciprocal row of order p^e contributes either zero or p^(e−1) times a unit, according to whether its pairing with λ has exact order p. If an element has order at most p^t, each of its coordinate components has order at most p^t and is killed in the pairing by the divisibility of λ. Conversely choose an index i attaining t and take an element supported in that coordinate, of order p^(t+1). Its pairing has exact order p. The minimum reciprocal entry valuation is therefore t, proving the sharp threshold.

## Exact census, and why the map convention matters

Write N(H) for the number of cyclic subgroups of H including identity. The count of marks at threshold exponent n−1−t is exactly

    N(p^t·B) − N(p^(t+1)·B).

To restrict the census to marks of a specified order p^d, replace each N by the count of cyclic subgroups of exactly that order. For B=(C_(p^b))^r, a mark of order p^d has t=b−d, so its row-weighted threshold is n−b+d−1. In rank two this is b+d−1.

For the *transposed* map the same reciprocal inversion instead weights its column by the chosen mark's own order. The geometric question is still whether some reciprocal evaluation is a unit prior to weighting, which is always true by the same single-coordinate test. Thus for a mark of order p^d the transpose threshold is n−d, independently of t. The two thresholds can run in opposite directions. In balanced rank two their difference in signed order is 2d−b−1, and the full-order mark needs p^(2b−1) on the row-weighted side but p^b on the transpose side, the reverse of the order-p case.

This is an exact singleton support calculation, not a Smith decomposition on multiple simultaneously erased marks or an arithmetic projective lift.
