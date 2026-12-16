# Signed Collatz return lags and the ternary mantissa clock

This uses the [exact signed reciprocal-multiplier budgets](https://github.com/eliottcassidy2000/math/blob/0872c84b679ab2d631a4c0ca3d7961eb99b130d0/research/collatz-individual-orbit-power-sparsity-from-parity-survival.md) and the [uniform height-interval capacity](https://github.com/eliottcassidy2000/math/blob/f424d5cdf976e4ae06a9d949f4a7812c0aaeab7d/research/collatz-recursive-occupancy-entropy-threshold.md). For any nonperiodic signed shortcut orbit, the fractional base-three log is asymptotic to one irrational rotation. This gives a height-sensitive **Bohr constraint on return lags**, with no parity-word search and with an error uniform over all lags. It is conditional on nonperiodicity, not a statement that a nonperiodic Collatz orbit exists.

Let n_j>0 be magnitudes on either sign s, alpha=log_3 2, o_j count odd steps, and P_j=2^j n_j/3^o_j. On an odd step P gains the relative factor 1+s/(3n_j); it is unchanged on even steps. The once-counted reciprocal budget makes P_j converge to some finite L_s>0. Positivity of the limit on the minus rail follows because the absolutely convergent sum of log(1−1/(3n_j)) has a finite value (all n_j>=1). Thus
```
log_3 n_j ≡ log_3 L_s − j alpha + e_j  (mod 1),
e_j = log_3(P_j/L_s).
```
For the plus sign e_j increases to zero; for the minus sign it decreases to zero. Let m_t=min_{j>=t} n_j; nonrepetition implies m_t tends to infinity. With theta=H₂(alpha), dyadic shells and the uniform occupation bound give
```
|e_t| <= C m_t^(theta−1)/sqrt(log(2m_t)).
```
Indeed the log tail is bounded by an absolute constant times the reciprocal sum over future heights, which are distinct. This can also be plugged into any stronger uniform occupation estimate; no rate for m_t itself as a function of t is claimed.

## Consequences for the marked board

If n_j and n_(j+k) are both in [B,B+W] with j>=t, then
```
distance(k alpha, Z) <= log_3(1+W/B) + |e_t|.
```
This follows by subtracting the phases: the signed error difference has magnitude at most |e_t|, rather than twice it, by monotonicity. The error also has a known sign, so for an oriented height window one of the two sides of the allowable circular interval is tighter. Compare the distinct [integer numerator constraint on individual lags](https://github.com/eliottcassidy2000/math/blob/364127c874fbbcb11002bea878caf45359dde534/research/collatz-dynamic-ternary-endpoint-occupancy-logarithmic-gain.md), which does not require any late lower bound. Here a continued-fraction gap for alpha excludes the marked return even for lags larger than the usual direct-numerator screen.

For any block of N consecutive times starting at t or later and any circular interval J of ternary mantissa phases, its observed proportion differs from |J| by at most D_N(alpha)+2|e_t|, where D_N is the circular discrepancy of the first N points of the exact rotation. Enlarge or shrink J by the one-sided maximum perturbation; the same discrepancy handles any starting phase. For a convergent denominator q_n one can take D_(q_n) ≤4/q_n by comparing with the equally spaced rational grid p_n/q_n. Thus every nonperiodic orbit, on either rail, is asymptotically Benford in base three, with the bound on every sufficiently late block. This converts the late orbit into a nearly rigid logarithmic phase even though its parity word need not be understood. It is distinct from [Lagarias–Soundararajan's almost-all finite-prefix Benford results](https://www.cambridge.org/core/journals/journal-of-the-london-mathematical-society/article/abs/benfords-law-for-the-3x1-function/B3398CC79AA9D35F8EA928233D003248) in general bases.

Archive moves: [clock versus physical path](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/signed-collatz-odd-conjugacy-midpoint-and-tower.md), [ordered boundary charges](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ordered-pooled-boundaries-and-weighted-cycle-localization.md), and [the marked torus of matrix comparisons](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/tournament-matrix-tensor-holonomy/cyclic-contractions.md) motivate retaining the finite signed phase rather than modeling the whole itinerary as random.
