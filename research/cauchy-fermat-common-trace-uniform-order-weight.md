# The Fermat common-trace collision weight is uniformly bounded

[Heraclitus's joint trace sieve](https://github.com/eliottcassidy2000/math/blob/e087e5eb30811348ed8ae7256f1ca35ebc933d74/research/heraclitus-fermat-common-trace-adjacent-rung-fourth-root-sieve.md) gives O(H^(1/4)exp(S_M/2)) common traces at adjacent rungs and one common marked depth, with M=2^n and S_M=Σ_(ℓ|2^M−1) log(ℓ)/ℓ. The exact-order stratification of the [Fermat/Bott atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fermat-bott-clock/README.md) shows that S_M is bounded by an absolute constant, uniformly in n. Thus the same adjacent-rung argument gives **O(H^(1/4)) with an absolute constant**, independently of both rung and depth.

## Charge each exact doubling order once

For t≥2 list the primes with ord_ℓ(2)=t in increasing order as ℓ_1,…,ℓ_J. They all divide 2^t−1, so J≤t. By Lagrange's theorem they are 1 mod t, so ℓ_j≥jt+1. Since log(x)/x decreases for x≥3,
\[
\sum_{\operatorname{ord}_\ell(2)=t}\frac{\log\ell}{\ell}
\le \sum_{j=1}^t \frac{\log(jt+1)}{jt+1}
\le\frac{\log(t^2+1)}{t}(1+\log t).
\]
For ℓ dividing 2^M−1 with M=2^n, the possible orders are t=2^j, 1≤j≤n. The displayed bound is summable over those orders, by comparison with Σ j²/2^j. No assertion about the distribution of primes in progressions is necessary. The gain comes from using the cumulative spacing ℓ_j≥jt+1 within each order, instead of using only the smallest permitted divisor.

## Fixed gaps have the same uniformity in the rung

For rungs n and n+d with fixed d≥1, the difference of the square-test constants is a power of two times 2^[2^n(2^d−1)]−1. Thus a collision order t lies among 2^j b with b dividing 2^d−1. Summing the same bound over j≥0 (omitting t=1) and finitely many b shows collision weight O_d(1), uniformly in n. The two-rung fourth-root bound is consequently uniform in the rung at each fixed gap d, under the same marked trace and common depth conditions. The other bad primes divide the two Fermat discriminants; each has exact doubling order 2^(n+1) or 2^(n+d+1), respectively, and the displayed bound directly controls their total omitted weight too. The argument uses no equivalence between separate traces at different rungs.

This is a density bound on a joint necessary condition. It does not establish that a common trace exists, that any of the individual later Fermat numbers is composite, or that there are only five Fermat primes.
