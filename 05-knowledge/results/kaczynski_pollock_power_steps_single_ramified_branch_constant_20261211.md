# The sole ramified lift explains the entire perfect-power Euler correction

2026-12-11. This completes the constants in the [perfect-power Pollock step law](kaczynski_pollock_edge_perfect_power_steps_cubes_23_obstruction_20261211.md). For every fixed k≥2, the mean arithmetic constant is the same; the only change relative to k=1 comes from one nonlifting marked root at 3803.

Let q=3803, f(v)=750v³−450v²+25v+24. Its discriminant factors as

    −3,565,312,500 = −2²·3·5⁷·3803.

The primes 2,3,5 were excluded from every common step before the power restriction, so every allowed prime other than q has simple reduction and hence ρ(p^e)=ρ(p) for e≥1. At 3803 the roots mod q are 643 and 1200. One may check there are no others either by division by the linear factors or because the second root is double and the first simple. The short exact data are

    f(643)≡0,  f'(643)≡195 (mod q),
    f(1200)≡0, f'(1200)≡0 (mod q),   f(1200)/q≡1316 (mod q).

The first root lifts uniquely. For the second, f(1200+jq)≡f(1200)≠0 mod q² for every j, so it has no lift even to q². Therefore ρ(q)=2 and ρ(q^e)=1 for e≥2.

In the unpowered step mean, this Euler factor at z=1 is

    Z_q = 1+2/q+1/[q(q−1)] = q/(q−1)+1/q.

For n↦ρ(n^k) it is q/(q−1) for all k≥2. All other Euler factors, including the excluded-prime factors, agree exactly. In particular

    K_k/K₀ = q²/(q²+q−1)      for every k≥2,

where K₀ denotes Hadamard's unpowered constant (K_1 in the perfect-power note). This differs from 1 by exactly the limiting unpowered edge proportion

    1/(q Z_q) = (q−1)/(q²+q−1)

of steps with v_q(G)=1 **and the physical carry root congruent to 1200**. Indeed extracting the prime power q^e from the root-count step scales the mean by ρ(q^e)q^(−e), and removing its Euler factor costs 1/Z_q. The factor removal is justified by absolute convergence of the reciprocal local series at 1/q: here it is (1−t)/(1+t−t²), with roots away from the disk |t|≤1/q. CRT uniformity in the remaining phase and the equal weight of root choices carry this local proportion to the actual edge. Thus the exact correction is the literal deletion of one ramified branch, not an average of the two good Frobenius species. In every k≥2 power sector, v_q(n) is instead asymptotically geometric with probabilities (1−1/q)q^(−e), e≥0, and on positive exponents the marked root is forced to the simple lift.

For the admissible k with 3∤k and 23∤k, the product of the seven CRT row constants divided by its k=1 value is

    (5/6)^[5|k] · (11/8)^[11|k].

This follows immediately from the exact table: only the 121 and 23 rows change once the globally excluded exponents have been removed. Thus all nongeometric constants at k≥2 reduce to these two periodic rescalings and the one named ramified branch. The coarea densities still depend on 1/k as in the previous note.
