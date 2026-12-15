# Uniform residue rates uniquely maximize second-tier recovery

[Euclid's colored birthday law](https://github.com/eliottcassidy2000/each-problem/blob/1bc78216869e54d8a57f9cf1d8515e481858caab/gilbreath/two-tier-birthday-colored-erasure-law.md) shows that total loss mass does not determine recovery. Here is the exact extremal comparison when the first-tier rate and total second-tier rate are held fixed.

Take fixed offset h≥1, J the least power of two ≥h, and label j by the column (1+t)^j mod t^h, 0≤j<J. Let the independent Poisson arrival rates at the J labels be μ_j, with sum μ. The first-tier survival factor is held fixed. **Among second-tier profiles with total μ, recovery is maximal for μ_j=μ/J and minimal for a single occupied label.** For h≥2 and μ>0, the uniform maximum is unique, and the minimizing profiles are precisely the single-label profiles. The minimum second-tier factor is exp(−μ)(1+μ).

## Proof

Recovery in this tier means that all arrived columns, with multiplicity, are linearly independent. In particular no label can occur twice. The Poisson formula is
```
  exp(−μ) · Σ_(I independent) ∏_(j in I) μ_j.
```
The columns define a linear matroid. Multiplication by 1+t cyclically permutes them, since (1+t)^J=1 modulo t^h, and is invertible. Fix k. The degree-k part of the sum is the basis-generating polynomial of the rank-k truncation matroid and is thus log-concave on positive weights by [Anari–Oveis Gharan–Vinzant, Log-Concave Polynomials I](https://arxiv.org/abs/1807.00929). Average any rate vector over all cyclic rotations. The average is uniform, and log-concavity says the value cannot decrease, since all the rotated values are equal. Extend to zero rates by continuity. This gives maximization separately in every degree, with k=0 constant.

The labels are nonzero, and for h≥2 they are pairwise distinct. Indeed, for 0<d<J the first nonconstant power of t in (1+t)^d has degree 2^v₂(d)≤J/2<h. Over F₂ that makes every pair of distinct columns independent. Thus the degree-two part is exactly (μ²−Σ μ_j²)/2, which strictly improves under uniformization unless the vector was already uniform. All terms of degree ≥2 are nonnegative and a single label kills all of them. If at least two labels carry positive mass the degree-two term is positive, proving the minimizing claim.

At h=2 this recovers the two factors (1+μ/2)² and 1+μ in Euclid's example. The argument applies to any fixed aggregate rates in the independent Poisson limit; it does not say that arbitrary finite per-age loss probabilities with the same sum have the same exponent, nor does it model prime input. The optimizing comparison is for a fixed first-tier factor.
