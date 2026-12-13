# Eliminate the neutral chain from one priced chronology query

Starting from [the four-chain DP](https://github.com/eliottcassidy2000/abstract-structures/blob/a87ac33490ea79a88e20921844fc45dfe15c17fb/concepts/guarded-computation/gilbreath-hot-poset-four-chain-compression.md), fix an admissible order of the nonzero drivers and ask whether some placement of the zeros fits the swap budget. Since a zero fold is the identity, all placements have exactly the same height trajectory at the nonzero ticks. The minimum placement cost is a sum of **independent cut minima** and can be computed in O(m log m + z) time, for m nonzero drivers and z zeros. This is elimination for a fixed nonzero order, not a reduced state count for finding that order. Compatible choices of the cheapest cuts are automatic.

Assume amplitude-only nonnegative inversion prices and no hard timing restrictions on zeros. Work with named nonzero ticks in their fixed candidate order, and keep equal zero labels in observed order (uncrossing equal zero labels cannot raise the cost). For a zero originally after k nonzero labels, let B_k be that original prefix, and let C_t be the candidate prefix of length t. Putting the zero at cut t costs
```
f_k(t) = sum_{a in B_k symmetric_difference C_t} c(0,a).
```
It changes exactly those zero/nonzero pairs whose order flips. The part of the bill for two nonzero ticks is unchanged and added separately.

## Individual cheapest cuts fit together

As t increases past a candidate tick a, the increment of f_k is +c(0,a) if a is outside B_k and −c(0,a) if it is inside. The B_k are nested, so for k increasing, every such increment is nonincreasing. In particular the *leftmost* minimizer t(k) is nondecreasing: if k<l but t(k)>t(l), the difference f_k(t(k))−f_k(t(l)) is strictly negative by leftmost minimality, and the same difference for f_l is at most that, contradicting minimality of t(l). Therefore choose all leftmost minima independently and insert the zeros in those nondecreasing cuts. The resulting schedule simultaneously attains every individual lower bound.

For all k, initialize f_0(t) as the prefix sum of the candidate weights. When the next original tick a enters B, add +c(0,a) to cuts before its position and −c(0,a) to cuts at or after that position. A range-add/range-min segment tree returns the leftmost minimum after each pair of updates. Count zeros at each observed prefix rank k, multiply by that minimum, and add over the ranks. This gives the claimed cost after constructing the two orderings. The same proof allows distinct nonnegative prices for crossing originally-left and originally-right zero pairs provided those prices still depend only on the nonzero amplitude: the update then adds the former price before the position and subtracts the latter after it.

## Why the amplitude mark matters

If different zero labels carry unrelated prices, their cheapest cuts may cross. Take observed order (a,zero1,b,zero2,c), candidate nonzero order (b,c,a), and weights on the three letters (a,b,c) equal to (5,1,1) for zero1 and (1,5,5) for zero2. Their unique minimizing cuts are 3 and 1, respectively. Taking a=2, b=1, c=3 makes all three crossings allowed in the hot-conflict model, so this is a pricing obstruction even in the permitted class. It does not challenge the individually labeled ideal-lattice DP.

Replayed 5,000 small instances with arbitrary repeated prices and original zero ranks using the full monotone cut DP and checked both costs and the nondecreasing leftmost cuts. See also [the weighted shared-gate theorem](https://github.com/eliottcassidy2000/math/blob/d2e4d50130d46027c916e3210711385167caaf97/research/gilbreath_chronology_weighted_shared_gate_erdos_20261213.md): this calculation erases a neutral observation without erasing the cost of moving past it. It does not show that any reordered schedule occurs on consecutive primes.
