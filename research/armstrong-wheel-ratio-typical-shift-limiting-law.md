# A limiting law for fixed-third-shift Armstrong wheel ratios

The [fixed-shift wheel extrema](https://github.com/eliottcassidy2000/math/blob/5fa4fb9e10630352dc18cc5eb7b356f596cb81c6/research/armstrong-fixed-third-shift-wheel-extremes.md) describe how large the plus/minus ratio can be. There is also an all-prime limiting law for its typical values, along shifts h=6,12,…,6N. Write the local ratio at prime p≥5 as F_p(h mod p). Independently sample U_p uniform modulo p. Then the limiting law is that of
```
R_* = (4/5) product_(p≥5) F_p(U_p).
```
The product is almost surely positive, and for every fixed real t its t-th moment equals (4/5)^t product over p≥5 of the finite averages of F_p^t. The same is the limit of the empirical t-th moments. This averages the ratio itself, not the two survival densities separately.

Proof. The local calculation bounds |log F_p(u)| by C/p² except at the two collision residues ±2, where it is at most C/p. Thus the independent logarithms are absolutely summable almost surely by summing their expected absolute values. On actual shifts h=6j, for p≥5 either collision has empirical probability at most 1/p+1/N and neither occurs at p>6N+2. Consequently the tail expected absolute log is at most O(Σ_(p>Y) p^(−2) + log(2N)/N), where the second term even follows from the ordinary harmonic bound. For any fixed finite Y the Chinese remainder theorem gives joint uniformity in the limit. The tail bound gives weak convergence of log ratios, hence of ratios.

To justify moment convergence, for any fixed t bound the absolute tilt by a constant times W(6j−2)W(6j+2) with W(m)=product_(p|m,p≥5)(1+C_t/p). By Cauchy–Schwarz it suffices to bound the empirical second moment of each W. Expand W(m)^2 as a sum over squarefree divisors d with coefficients bounded by C'_t^ω(d)/d. Here d≤6N+2 and coprime to 6, so its empirical divisibility probability is at most 1/d+1/N=O(1/d). Summing the resulting convergent Euler product bounds those moments uniformly. Applying the same bound with 2t gives uniform integrability. On the independent side the factors of the moment product are 1+O_t(p^−2); for example uniform integrability there follows from the analogous bounded second moments for finite products. This proves the claimed exact product formula.

This is a law of the local wheel ratio. It does not imply any asymptotic for actual Armstrong prime triples or resolve the unmarked triangle bound.
