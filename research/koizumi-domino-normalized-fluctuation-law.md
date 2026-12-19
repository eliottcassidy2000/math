# Exact fluctuation law at the surviving signed-domino heights

Use Koizumi’s [signed matching determinant](https://hexagonmath.org/pdf/2612.03977v1) and the [periodic zero mask and all-surviving growth law](https://github.com/eliottcassidy2000/math/blob/67d90ed3a0555db3d54ee5df7a3fbbb420f9fce3/research/koizumi-domino-sharp-growth-all-surviving-heights.md). For each positive interior eigenvalue write λ_i=2cos θ_i, and put α_i=θ_i/(2π). Include multiplicity. Fix one surviving odd residue class n=n₀+Lj, with L divisible by four and by twice each rational angle denominator (in units of π). Let T be the closure in the coordinate torus of the integer multiples of Lα. The normalized signed count, divided by its exact positive hyperbolic and endpoint factors, has empirical distribution equal to the pushforward of Haar probability on T by
```
x ↦ (−1)^((n₀−1)r/2) ∏_i sin(2π(x_i+n₀α_i))/sin θ_i,
```
where r counts positive adjacency eigenvalues with multiplicity. Thus normalized fluctuations need not be independent, even though the exponential rate is constant. The old distinction between a shared-port tensor and separate marginals is exact: only Fourier frequencies k with L k·α integral survive. To prove it, evaluate each torus character along the progression and sum its geometric series; the limit is its Haar integral, because the character is trivial on T exactly in the integral case. Approximate continuous functions by trigonometric polynomials.

For a concrete consequence, suppose there are no rational angles and the distinct α_i together with 1 are rationally independent. Let their multiplicities be m_i, and retain the normalization just given. Then the normalized absolute r-th moment, for real r>0, is
```
∏_i Γ((r m_i+1)/2) / [sqrt(π) Γ((r m_i+2)/2) sin(θ_i)^(r m_i)].
```
This follows by one sine integral per independent angle. Repeated eigenvalues must share a phase: even when the distinct angles are independent, replacing one repeated mode by independent copies changes the moments.

More generally if there is at least one irrational interior angle, the limiting law on each surviving class has no atom at zero and its support contains zero. Indeed the corresponding coordinate character maps T onto the whole circle and sends Haar to its uniform measure. Thus each such coordinate has a sine zero on a Haar-null closed set, and the rational coordinates are fixed nonzero. The product vanishes somewhere on the coset, and continuity and full support of Haar then give positive measure in every neighborhood of zero. In contrast with a fixed exponential rate, a constant positive lower bound on the normalized product is therefore impossible in these classes. This is an empirical statement for a fixed graph, not a degree-57 existence result or a claim about prime-gap statistics.
