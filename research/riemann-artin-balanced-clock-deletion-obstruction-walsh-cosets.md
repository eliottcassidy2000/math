# Forced Walsh cells give upper bounds on arbitrary clock deletions

The [signed projector repair](https://github.com/eliottcassidy2000/math/blob/0741d70d9f11301870be04f1e27af287f95a63fb/research/artin-balanced-clock-exact-two-shore-gram-batch-guarantee.md) provides sufficient conditions for arbitrary complementary-pair deletions at the balanced singleton horizon. Here is a separate necessary condition. Write n=2m, and assume all proper-cut moduli are ≤1/(n−1), the global optimum. For any ℓ independent even parity tests (independent modulo the full-port cut), **every joint assignment must have probability at least**
```
(n−2^ℓ) / [2^ℓ(n−1)],       provided 2^ℓ<n.
```
Thus a forbidden batch that deletes an entire such cell makes the optimum impossible, even if every named pair might be recoverable separately. Since these are even parity tests, a whole cell is a union of complementary state pairs.

The test is just finite Fourier inversion on the register of ℓ answers: its constant coefficient is one, and each of its 2^ℓ−1 other coefficients is one measured proper cut, with absolute value bounded by 1/(n−1). Independence modulo the full-port cut ensures that none of those nontrivial characters is the identically constant measurement. Complement symmetry of the law is not needed.

## Explicit deletion upper bounds

Choose ℓ=d−1 and have a named port agree with each of d−1 other named ports, i.e. test the span of the d−1 edges of the star. The joint answer with all equalities is the set of states in which those d ports are monochromatic. When d<n the tests are independent modulo the full cut. If 2^(d−1)<n, this cell cannot be empty. Yet deleting it costs only binom(n−d,m−d) complementary pairs: choose all d ports included and the other m−d occupied ports; the states with all d omitted are precisely their complements. This yields
```
largest universally tolerable batch ≤ binom(n−d,m−d)−1,
d=ceil(log₂ n), n≥6.
```
For 12 ports the universal guarantee is at most 27 pairs, and for 14 and 16 it is at most 119 and 494 pairs respectively. These are upper bounds, not matching the constructive lower bounds. In general the forbidden fraction is O(1/n): the monochromatic probability of the uniform middle layer is 2∏_(j=0)^(d−1)(m−j)/(n−j) ≤ 2^(1−d) ≤ 2/n. The necessary condition holds for any parity cell, so searching for a smaller one on the balanced slice may sharpen it.

A second exact check on the mechanism is the triple fiber. For any named triple, its monochromatic mass is exactly (n−4)/(4(n−1)): the indicator is one fourth of 1 plus the three pair characters, and all pair reads must be −1/(n−1) since their overall average attains the cap. The four-port and higher cells do not in general have a forced exact mass, but their lower bound uses genuinely higher cuts. This is the [Fano read](https://github.com/eliottcassidy2000/abstract-structures/blob/da6b66adf79a1f37bf40a00b73103b34a77f19b2/abstract-concepts/witt-homometric-triangle-fano-noise-frontier.md) distinction between all named incidences and their projections, and complements the [six-port gap](six-port-clock-one-hole-sharp-reoptimized-budget.md) and [eight-port free-hole construction](riemann-artin-balanced-six-to-eight-missing-state-robustness.md). It is a finite clock obstruction, not arithmetic spectral information.
