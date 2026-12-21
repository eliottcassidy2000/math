# The first dyadic denominator on a missing-coordinate face

This extends the all-even cubic idea in [the Slack discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797882361929049?thread_ts=1797873193.922369&cid=C0CR5PHT4LR) to an exact normalized cutoff. Use the integral degree representative via [Euler's Bier-basis argument](https://github.com/eliottcassidy2000/math/blob/7c853198155ea2dfda772eecd8b24880eca435e2/research/euler-prime-power-gauge-obstruction-without-a-junta.md). This resolves the even cubic cases left by [Erdős's reduction](https://github.com/eliottcassidy2000/math/blob/7233501865c0077aecdf387d89eb9c40f4de0bbc/research/erdos-cubic-gauges-even-halfweight-reduction.md).

**Theorem.** Let m be even and L=2^a with a=v₂(m). There is no ±1-valued slice function of degree d<2L that is orthogonal to constants and coordinate indicators. If m>L, the missing-coordinate average first acquires a dyadic denominator at exact monomial degree 2L, and the denominator there has exact 2-adic order one. So 2L is sharp for this particular normalized functional, not a claim of an attaining gauge.

Fix the omitted coordinate u. For an r-set avoiding u, the monomial mean on the face is w_r=(m)_r/(2m−1)_r. Monomials using u have mean zero. Factor by factor,
`
v₂(w_r) =
  a−v₂(r)           (1<=r<=L);
  v₂(m−L)−v₂(r)     (L<r<2L);
  −1                (r=2L, if m>L).
`
The first line uses the numerator factors m−i for i<r and denominator factors 2m−i for 1<=i<=r. Below L these have the valuations of i; m contributes precisely a. At i=L the denominator still has valuation a. In the second range the numerator has encountered m−L and the denominator still has the unshifted valuations. At r=2L, the exceptional denominator factor is 2m−2L: its extra valuation over 2L exactly cancels the numerator's extra valuation at m−L, leaving −1. The first two ranges are nonnegative since m−L is divisible by 2L if nonzero. The formula was checked by direct product valuations for all even m<=300.

If f is a sign, its positive indicator g=(1+f)/2 is integer-valued, and hence has an integral multilinear representative of degree <=d on the slice. If f is orthogonal to 1 and x_u, g has face mean 1/2. But the face mean of every integral polynomial of degree <2L belongs to Z_(2), a contradiction. If m=L use just the first range through r=m, enough for every degree on the slice.

Thus **no even half-weight carries a pure cubic Boolean gauge**. Also degrees 5 and 7 are excluded whenever 4 divides m, degrees 9 through 15 whenever 8 divides m, and so on. Combining this conclusion with [the odd normalized cutoff](https://github.com/eliottcassidy2000/math/blob/c58cc84af1e8f57303cac35750b62b59a29c1f21/research/hadamard-slice-primitive-binomial-functional-composite-gauge-cutoff.md) and [the independent exclusion at fifteen](https://github.com/eliottcassidy2000/math/blob/5c5b9a37d5ac6b8a97d13c0d4b29a20ef01c49a0/research/hadamard-halfweight-fifteen-cubic-gauge-random-matching-proof.md), cubic Boolean signs in the pure third Johnson layer occur exactly at half-weights 3 and 5. The parity-kernel interpretation on odd slabs is a separate step.