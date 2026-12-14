# The zero-dimensional cusp singular set is infinite in all finite iterated-log gauges

In the clipped first-moment model, let E be the noncusp phases at which the upward homogeneous-minus-actual symmetric remainder divided by h^s is unbounded for **every** real s>1. [The exact cusp test](https://github.com/eliottcassidy2000/math/blob/8217dced209d4fb9d24fd2383f8a4e30165e671c/research/ramanujan_polynomial_divisor_phase_exact_cusp_remainders_20261214.md) expresses this condition by the ratios w_m/d_m^(s−1); it also bounds the Hausdorff dimension by zero. Nevertheless, for every nonnegative integer j, E has **infinite Hausdorff g_j-measure in every nonempty phase interval**, where, for small r,
```
g_j(r) = 1 / (u log u log log u ⋯ log^(j) u),    u=log(1/r).
```
For j=0 the denominator is just u. This is about a Hausdorff gauge of the phase singular set, not an actual balanced-divisor count.

## A uniform lower bound on every odd-address weight

Fix one retained good prime p₀ with a positive root count. At the p₀-coordinate of the tilted product law, enforce V=m−1 for odd m≥3; at every other coordinate enforce odd part 1. The latter event has fixed positive probability: outside finitely many primes each loss is O(p^−2). At p₀ the tilted geometric law assigns the required value a probability comparable to m^τ p₀^(−(m−1)). The whole event lands at the m-th cusp. Thus for all large odd m,
```
 w_m ≥ exp(−C m).
```
This uses one coordinate for the full odd address, rather than the sharper prime-power asymptotic in the [Frobenius size dictionary](https://github.com/eliottcassidy2000/math/blob/cd74f255b15b55ce3d63b98ce805677b9709779c/research/polynomial_divisor_cusp_sizes_recover_frobenius_root_counts_20261214.md).

Take r_m=exp(−m L(m)), with L(m)=log* m (the number of successive natural logs needed to reach at most 2). This one choice is independent of j and s. If a noncusp belongs to infinitely many balls of radius r_m about the m-th cusp, then w_m/d_m^(s−1) diverges along those m for every s>1, since L tends to infinity. By the exact cusp test this limsup, with the countable cusp set removed, lies in E.

## The log circle straightens to the midpoint dyadic grid

Under y=exp(−θ), with the power of 2 chosen so y lies in [1,2), the addresses in one logarithmic period are the dyadic points y=m/2^k with 2^k≤m<2^(k+1) odd. This chart is bi-Lipschitz away from the identified endpoint. Every g_j is unaffected up to asymptotic equivalence by multiplying radii by a constant. A more explicit way to use this is to take target balls in y of radius c r_m with one sufficiently small fixed c, so they map inside the phase balls.

For fixed j and sufficiently large m, L(m)≤log^(j+1)m. Consequently at level k the enlarged y radii g_j(c r_m) are bounded below by a constant times
```
 2^(−k) · (k log k ⋯ log^(j) k)^−1,
```
with denominator k when j=0. In x=y−1, the union of the corresponding narrower windows is exactly the event that the (k−1)-fold doubling map lands within c_j/(k log k⋯log^(j)k) of 1/2. Their Lebesgue masses have divergent sum.

## Direct Borel–Cantelli and mass transfer

Write E_k={x: 2^(k−1)x mod 1 lies in J_k}, where J_k is the centered interval above and p_k=|J_k|. If l>k, the intersection has measure ∫_(J_k) 1_(J_l)(2^(l−k)x mod 1)dx. Partitioning J_k into complete periods and at most two partial periods shows that its discrepancy from p_k p_l is at most 2 p_l 2^(−(l−k)). Thus the variance of the number of hits through n is O(Σ_(k≤n)p_k). Take a subsequence on which the mean is at least the square of the subsequence index and apply Chebyshev and Borel–Cantelli. Almost every point lies in infinitely many enlarged balls. This proves full Lebesgue measure in every interval of the chart.

Now apply [Beresnevich–Velani's Mass Transference Principle, Theorem 2](https://annals.math.princeton.edu/2006/164-3/p06) in dimension one, with dimension function g_j. It is increasing near 0, and g_j(r)/r is monotone there. The Hausdorff g_j-measure of the unexpanded limsup in each interval is the measure of the whole interval, which is infinite since g_j(r)/r→∞. A countable set has zero g_j-measure since g_j(r)→0; removing the cusp addresses is harmless. Local chart comparison transfers the infinite gauge measure to the phase circle.

The same limsup gives every j and every order s: neither the balls nor the exceptional set need to be chosen anew when the gauge or order changes. The mechanism is dyadic shrinking-target recurrence; it is not an assertion that the exceptional set has positive ordinary Hausdorff dimension.
