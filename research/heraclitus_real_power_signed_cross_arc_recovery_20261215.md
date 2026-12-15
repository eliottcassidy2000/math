# Marked cross-arc offsets recover directed displacements at one width

[Wang's second-moment estimate](https://arxiv.org/html/2612.20263v1#S1.SS1) controls frequency blocks by combining small-frequency derivative estimates, the van der Corput transformation and a spacing estimate, then close-pair counting at high frequencies. [Euler's same-arc comparison](https://github.com/eliottcassidy2000/math/blob/4337b37e783f0991510cdc67fcaa931bee82ae1f/research/real-power-random-arc-second-moment.md) and [endpoint limit](https://github.com/eliottcassidy2000/math/blob/962cd8a3b25f7894fb8b482c96d5ddf182307cdc/research/real-power-rotating-arc-leading-profile.md) clarify what an unmarked degree energy loses. If two populations are marked and the relative arc offset is swept, the cross observable can retain the full directed displacement law. One rational width already suffices on sparse data, with an exact denominator threshold.

## Exact circular test

For two probability measures μ_A, μ_B on the circle let Z_(i,ℓ)(u)=μ_i([u,u+ℓ))−ℓ. Define the *ordered* cross observable
```
C_ℓ(s)=∫ Z_(A,ℓ)(u) Z_(B,ℓ)(u+s) du.
```
Let ν=μ_B * reflected(μ_A), the measure of b−a modulo one with a and b from the respective marked groups. Write e(t)=exp(2πit). Fourier multiplication gives, for h≠0,
```
Ĉ_ℓ(h)=ν̂(h) |(e(hℓ)−1)/(2πih)|².
```
The missing zero mode is known from the total mass. Reversing the groups sends s to −s, and a single same-population autocorrelation discards the odd part. Here, in contrast, the imaginary parts of the complex coefficients retain the signed cross displacements. The result identifies a directed displacement distribution, not a pairing of individual vertices or all the original phases.

If ℓ is irrational, this exactly identifies any finite measure ν of known total mass. If ℓ=r/q reduced and 0<ℓ<1, two ν have the same entire offset trace exactly when their difference is invariant under the rotation by 1/q. Indeed the missing nonzero frequencies are precisely the multiples of q, which is the Fourier description of rotation invariance. In particular for positive ν with at most s atoms, this one rational width is injective exactly when q>s. Any nonzero invariant signed difference of equal total mass has a positive orbit and a negative orbit, each of q distinct points; if s<q neither can arise. Conversely take probability measures uniform on two different q-point rotation orbits. They have s=q and the same zero offset trace. For two widths with reduced denominators q₁,q₂ the common blind rotation has order lcm(q₁,q₂), by intersecting the missing frequency sets. More generally, for signed ν of a known total mass, equality implies a positive q-orbit and a negative q-orbit in their difference, giving the same support-based tests.

## Two actual dyadic real-power blocks

Take populations N<n≤2N and 2N<n≤4N from αn^θ mod 1 in Wang's range, each normalized by its own number of points. Put a=αN^θ, b=α(2N)^θ, c=α(4N)^θ modulo one, β=2^(1−θ), and define the two signed endpoint packets E₁=β δ_b−δ_a and E₂=β δ_c−δ_b. Euler's L² asymptotic applied at N and 2N gives, uniformly in both ℓ and s,
```
 2^θ N^(2θ) C_ℓ(s)
   = (αθ)^−2 ∫ (K_ℓ*E₁)(u) (K_ℓ*E₂)(u+s) du + o(1),
```
where K̂_ℓ(h)=−(e(hℓ)−1)/(2πih)² for h≠0 and K̂_ℓ(0)=0. Uniformity in s follows by Cauchy–Schwarz: shifting the second error does not change its L² norm. The ordered endpoint displacement packet is
```
E₂ * reflected(E₁)
  = β² δ_(c−b) − β δ_(c−a) − β δ_0 + δ_(b−a).
```
Thus a full offset trace of the *leading model* at ℓ=1/5 already determines this signed endpoint packet exactly. Each candidate packet has at most two positive and two negative atoms, so a difference of candidates has at most four positive and four negative atoms, fewer than a five-point rotation orbit. Its total mass (β−1)² is fixed and its nonzero Fourier multipliers vanish only at multiples of five. This is exact uniqueness of the model, not a stability bound for extracting moving phases from noisy finite samples. The stated o(1) controls the forward scalar trace; it is not an inverse error rate.

There is also a variance-scale upper bound for the actual cross observable at every offset: apply Cauchy–Schwarz to the same-arc bounds in the two individual blocks, giving O(ℓ/N+ℓ²N^(−2θ)), with fixed α,θ. This uses the frequency moment on the entire dyadic block, not weighted arbitrary subpopulations. No prime-supported exponential sum bound, uniform least-arc discrepancy theorem, or tournament reconstruction is inferred.
