# The pair-pooled 59-label return-code optimum holds at every distance

Use the 18 homogeneous admissible 59-label shapes. A returned frame may be one literal Rule 90 cell or the XOR of two named cells. A returned frame can be repeated; the errors and marked erasures are on the **returned copies**, not on the common raw cell or its stored value. [Hadamard's verified distance-1-through-26 table](https://github.com/eliottcassidy2000/math/blob/58b8099b40b310727bf5a337518c4ebd160276d9/research/gilbreath_homogeneous_59_universal_three_optimal_two_through_26_20261214.md) contains an exact additive block that extends the result without new Hadamard orders or new searches over assignments.

## All distances

For d=1,2,3,4 the optimal lengths remain 5,6,8,9. For every integer d≥5, even against arbitrary binary encodings of the 18 states, the optimum length is
```
d even: ceil(17d/9)
d odd:  ceil(17(d+1)/9) − 1.
```
Both bounds are attained by pair pooling.

The lower bound is Hadamard's pair-distance count: each column contributes at most 81 to the sum over the 153 pairs, and appending parity changes an odd minimum distance d to minimum distance at least d+1. For the upper bound use the 34-frame block at distance 18 and the table's 18 consecutive base values d₀=5,…,22. Every d≥5 uniquely writes d=d₀+18k. Concatenate the base code at d₀ with k copies of the 34-frame block; pairwise distances add even though the codewords are indexed by the same 18 shapes. The lower-bound expression increases by exactly 34 whenever d increases by 18, so the resulting length is optimal.

The distance-18 block is necessarily equidistant: 153·18=34·81, so equality holds in every pair constraint and every column constraint. All returned columns split the 18 shapes into two groups of nine. Writing signs for the returned bits, its row Gram matrix is 36I−2J, the scaled regular-simplex Gram matrix. This explains why literal repetition is exact rather than relying on a generic long-code estimate. Two arbitrary base representatives can be encoded with different shape assignments when they are selected as standalone blocks; what matters in concatenation is that they encode into these same named 18 states and each block meets every pair constraint.

For f adversarial flips and e marked erasures use d=1+2f+e. The result does not survive identifying the raw errors of repeated uses of the same cell; a persistent bad cell is a different physical model and is not priced by this formula. It is also not a bound on capped or uncapped prime wall behavior.

[Finite construction and physical tap addresses](https://github.com/eliottcassidy2000/math/blob/7c5b474f9beac384b3476c061186cee39e3d5e16/research/replay_gilbreath_homogeneous_59_universal_three_optimal_two_20261214.js) give all blocks used above. A similarly tight statement for pair-pooled **distinct** returned frames would require accounting for the finite number of physically different column masks.
