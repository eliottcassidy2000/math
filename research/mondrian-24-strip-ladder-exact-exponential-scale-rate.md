# The 24-piece alternating Mondrian ladder has a sharp exponential integer scale

The [strip ladder from Slaughter’s rectangle](https://github.com/eliottcassidy2000/each-problem/commit/b343736c7c911f3d03e0dc734b3622371cee357b) produces every piece count n≥24 by adding equal-area strips and uniformly clearing denominators. Let C_n be the **least positive integer uniform scale** making every coordinate integral at step n in this named ladder, starting from the displayed 16128×13200 coordinates. Then
`log C_n = (1+log 2)n+o(n)`.
Both side lengths have the same logarithmic growth rate; area has twice that rate. This is the cost of this particular ladder, not a lower bound for all Mondrian constructions or for anisotropic scaling.

## Recover the scale using only running boundaries

Write W_k and H_k for the right and bottom boundary after reaching k pieces, using the same top-left origin at every step and appending on the right or bottom. Every coordinate at stage n is an original integer coordinate or a boundary value W_k or H_k, 24≤k≤n. Conversely each such boundary survives as a tile coordinate after appending. So C_n is exactly the lcm of their reduced denominators. When k is odd multiply the width by k/(k−1) and hold height fixed; when k is even multiply the height by k/(k−1) and hold width fixed. This follows from preserving the original tile area and adding one tile.

For each prime p, write the valuation of each factor k/(k−1) as a sum of indicators of p^j-divisibility. For odd p, at a fixed p^j, successive multiples alternate in parity, so the counts of odd and even multiples on the width rail differ by at most one (the same holds for the height rail). Thus the denominator exponent of either boundary is at most floor(log_p n). For p=2 all numerator terms on the width rail are odd; its negative valuation is bounded by v₂(n!)=O(n) by this estimate alone. The dyadic prime contributes separately: the width denominator exponent is exactly
`max(0, Σ_{even k=24}^{n−1} v₂(k) − v₂(16128))`.
The height valuations are increasing, never negative, since its numerators are even and denominators odd. The sum over even k equals v₂((n−1)!) minus a constant, so the dyadic contribution to log C_n is n log 2+O(log n).

For any odd prime p>sqrt(n) and p>24, only first powers occur. In the width rail the first contributing multiple is the odd numerator p, so its valuation above the initial one stays in {0,1}. The height rail sees p in the denominator when the count reaches p+1; its valuation above the initial one is in {0,−1}. For n sufficiently large these primes do not divide the initial dimensions. Each such p≤n−1 therefore occurs in C_n exactly once, with no other prime above sqrt(n) except possibly the boundary prime n, which cannot contribute a denominator. Odd primes ≤sqrt(n) contribute O(sqrt(n) log n) in total. The odd-prime log contribution is consequently n+o(n), by the prime number theorem (Chebyshev theta form).

Combining the disjoint contributions gives the combined rate
`log C_n=(1+log 2)n+o(n)`.
The rational width and height are both of order sqrt(n): their multiplicative increments are alternate terms of log(1+1/(k−1)), each summing to ½ log n+O(1). Hence the two integer sides have the same combined exponential rate, and area has twice that logarithmic rate.

This separates two meanings of retaining the same tile: abstract geometry costs one strip per stage, but keeping a shared integer grid pays both the accumulating dyadic valuation and the many once-only odd primes. The scale does not measure the enumeration proving minimum piece count.
