# Two-sided core count for short windows in Erdős #935(iii)

Fix a block length k≥3 and a positive retained fraction c. For starts n in any interval [X,X+H], 1≤H≤X, with Q₂(∏(n+i))≥c∏(n+i), the number of exceptions is
```
O_(k,c)( 1 + X^(2/7) + (H/√X)^(4/5) ).
```
In particular the bound is O(X^(2/7)) uniformly in windows of length at most X^(6/7). On a full dyadic band it gives back the X^(2/5) scale of the [one-orbit bound](https://github.com/eliottcassidy2000/math/blob/fc7847303362e9d16a70fd3cdb4e94bd97719137/research/erdos-935-decaying-fraction-exception-count.md), not a pointwise result.

As before write n+i=a_i b_i³ u_i², with a_i the exponent-one factor and b_i the squarefree product of primes having odd exponent at least three. The bounded correction from individual to whole-product powerful parts keeps the a_i in a fixed finite bank. If b_0,b_1≤Y, their named squarefree kernels a_i b_i give O(Y²) pairs. The one-Pell-orbit estimate gives at most one start per pair in [X,2X].

For the large branch, suppose b_i>Y at one of those two sites. Fix a_i=a and switch the order of enumeration: first take u≤U=O(√X/(√a Y^(3/2))), then constrain b by the endpoints of a b³ u² in the interval. The possible b form an interval of length O(H/(X^(2/3) a^(1/3) u^(2/3))). Count its integers by length plus one. Summing u^(−2/3) through U gives
```
O_(k,c)( H/(√X √Y) + √X/Y^(3/2) ).
```
Integer endpoints and a bounded shift i do not change this estimate. If U<1 there are no such terms. The sum of both branches is minimized to the claimed order by taking Y=max(1, X^(1/7), (H/√X)^(2/5)); this follows by bounding each large-core term by Y². No distribution of Pell orbits or squarefree kernels is assumed. The gain is to count the complementary square coordinate u on the large-core branch, without discarding the names of the small-core Pell pairs.
