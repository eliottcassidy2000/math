# No fixed denominator saves a degree on the Padé root gate

For a fixed rational one-axis Padé extremizer f=tQ of nonzero unit-root degree r, ask for a rational formula on **every** unit slope whose denominator is fixed over Q and nowhere zero on that torus at all sufficiently large good primes. Such a denominator cannot reduce the numerator degree, even if a choice among a fixed finite menu is allowed. In particular a proper nonempty fixed-point set of Frobenius still costs degree p−2 at all sufficiently large primes of that kind. This is an everywhere-reporting result, not a new charge at the selected nonroot.

## All monomial weights are separated on proper root subsets

The [Bessel/Frobenius calculation](https://github.com/eliottcassidy2000/math/blob/933628932ce2be3047dd3e4e599b6925a8926a1b/research/roth_pade_root_floor_bessel_frobenius_density_and_archimedean_gate_20261215.md) contains the needed inverse from the square-root mark and shows the roots have Galois group S_r. It also gives a³ Q′(a)²=c² on the full root set. If the denominator is t^k, k≥0 fixed, the top numerator coefficient for the correction is proportional to the first weighted root moment
```
Σ_(a in R) a^(k+3) Q′(a).
```
For a proper nonempty subset R, vanishing in characteristic zero would, by transposing an inside root with an outside root, force **all** the values a^(k+3)Q′(a) to coincide. Squaring this equality would force all a^(2k+3) coincide. In particular all r roots would have the same real absolute value.

For r≥3 the Padé roots never have the same absolute value. Here is an elementary check valid in every degree, not just small examples. Normalize λ²=1. Write e_j for the elementary symmetric functions of the roots and α=r!/(2r)!. Coefficient comparison in z^(2r)P_r(−1/z)P_r(1/z) gives
```
e_1 = 1/[4(2r−1)],  e_r = α²,  e_(r−1)/e_r = 2r(r+1).
```
For the last identity the two ratios of the top Padé coefficients to the leading coefficient are r(r+1) and r(r−1)(r+1)(r+2)/2, and their signed product difference is −2r(r+1). If all roots had modulus ρ, then 1/a=conj(a)/ρ², so e_(r−1)/e_r=e_1/ρ², and also ρ^(2r)=α⁴. Consequently
```
[(2r)!/r!]^4 = [8r(r+1)(2r−1)]^r.
```
Choose an odd prime strictly between r and 2r by Bertrand. Its valuation on the left is 4, whereas on the right it is divisible by r. This excludes every r≥3 except r=4, where the two displayed bases are 1680 and 1120. Scaling by rational λ²≠0 does not affect the equal-modulus question. For r=2 the two roots can have equal absolute value, but a proper nonempty subset is a singleton with a nonzero summand, so no transposition argument is needed there.

Thus for every fixed k and r≥2 all the proper nonempty subset sums above are nonzero algebraic numbers. Their product is a nonzero rational number by symmetry, so outside its finite bad-prime support none vanishes upon reduction. This is stronger than the k=0 test in the previous note. It is not uniform over exponents k that grow with p.

## Denominator conclusion

A denominator whose coefficients are fixed over Q and whose reduction is nonzero at every unit slope for all sufficiently large good primes must be a scalar times a monomial. Indeed after removing its monomial factor, any nonconstant integral factor with nonzero constant term has infinitely many prime divisors of values by Schur's theorem; outside its finite bad-prime set each such prime witnesses a nonzero residue root. This is the same fixed-denominator criterion as in the [geometric root-gate frontier](https://github.com/eliottcassidy2000/math/blob/6be34e3f9335ead69b735fe17d0a6dfbf9e24e97/research/roth_root_gate_cross_prime_denominator_rigidity.md).

For t^k and partial nonempty splitting the top Fourier coefficient of t^k times the correction is nonzero by the weighted subset test, hence the numerator requires degree p−2. At complete splitting the polynomial floor p−1−r is already attained without a denominator, and multiplying by any denominator that is nonzero on the torus cannot beat it: the numerator of the correction still vanishes at all p−1−r nonroots and is nonzero at the roots. At no-root primes the correction is absent. The bounded nonroot polynomial times t^k does not affect these high-degree statements for large p. Taking a union of the finitely many exceptions handles any fixed finite menu.

The [root-gate Fourier atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/09f78024feb860c4532b4a2072b5941c3a153a4b/abstract-concepts/root-gate-fourier-moments-and-binomial-rigidity.md), [marked Hermite translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/heraclitus_split_budget_to_hermite_puncture_20261215.md), and [absolute-shtuka docket](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka) supply three separate tests: retain the weights, prove the named congruence test, then ask whether the resulting whole-torus degree is relevant to the selected source witness. It is not an obstruction to the bounded marks already admitted there.
