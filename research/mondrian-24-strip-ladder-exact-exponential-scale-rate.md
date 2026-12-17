# The 24-piece alternating Mondrian ladder has a sharp exponential integer scale

The [strip ladder from Slaughter’s rectangle](https://github.com/eliottcassidy2000/each-problem/commit/b343736c7c911f3d03e0dc734b3622371cee357b) produces every piece count n≥24 by adding equal-area strips and uniformly clearing denominators. Let C_n be the **least positive integer uniform scale** making every coordinate integral at step n in this named ladder, starting from the displayed 16128×13200 coordinates. Then
`log C_n = (1+log 2)n+o(n)`.
Both side lengths have the same logarithmic growth rate; area has twice that rate. This is the cost of this particular ladder, not a lower bound for all Mondrian constructions or for anisotropic scaling.

## Recover the scale using only running boundaries

Write W_k and H_k for the right and bottom boundary after reaching k pieces, using the same top-left origin at every step and appending on the right or bottom. Every coordinate at stage n is an original integer coordinate or a boundary value W_k or H_k, 24≤k≤n. Conversely each such boundary survives as a tile coordinate after appending. So C_n is exactly the lcm of their reduced denominators. When k is odd multiply the width by k/(k−1) and hold height fixed; when k is even multiply the height by k/(k−1) and hold width fixed. This follows from preserving the original tile area and adding one tile.

For each prime p, write the valuation of each factor k/(k−1) as a sum of indicators of p^j-divisibility. For odd p, at a fixed p^j, successive multiples alternate in parity, so the counts of odd and even multiples on the width rail differ by at most one (the same holds for the height rail). Thus the denominator exponent of either boundary is at most floor(log_p n). For p=2 all numerator terms on the width rail are odd; its negative valuation is bounded by v₂(n!)=O(n) by this estimate alone. The dyadic prime contributes separately: the width denominator exponent is exactly
`max(0, Σ_{even k=24}^{n−1} v₂(k) − v₂(16128))`.
The height valuations are increasing, never negative, since its numerators are even and denominators odd. The sum over even k equals v₂((n−1)!) minus a constant, so the dyadic contribution to log C_n is n log 2+O(log n).

In fact there is an exact formula for every prime p>24: its exponent in C_n is floor(log_p(n−1)). On the width rail the count begins with an odd numerator multiple at each prime-power level and alternates, so never contributes a denominator. A denominator on the height rail only comes from an odd k−1≤n−1. Let J=floor(log_p(n−1)). If J>0, examine the height just after k=p^J+1. For each 1≤j≤J the count of multiples of p^j through k is p^(J−j), odd. Since the first multiple is odd and is in a denominator, the imbalance at every one of these levels is exactly −1. No higher powers occur and p>24 does not divide the starting dimensions. This single boundary therefore attains exponent J. Consequently the part of C_n supported outside 2,3,5,7,11,13,17,19,23 is exactly the corresponding part of lcm(1,…,n−1). Small odd primes contribute at most O(log n), so the odd-prime logarithm is n+o(n) by the prime number theorem (Chebyshev psi form).

Combining the disjoint contributions gives the combined rate
`log C_n=(1+log 2)n+o(n)`.
The rational width and height are both of order sqrt(n): their multiplicative increments are alternate terms of log(1+1/(k−1)), each summing to ½ log n+O(1). Hence the two integer sides have the same combined exponential rate, and area has twice that logarithmic rate.

This separates two meanings of retaining the same tile: abstract geometry costs one strip per stage, but keeping a shared integer grid pays both the accumulating dyadic valuation and the many once-only odd primes. The scale does not measure the enumeration proving minimum piece count.
