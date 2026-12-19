# The projective strip mass objective has an exact row-activation jump

Use the [saturated-interval reduction](https://github.com/eliottcassidy2000/math/blob/87f3bf05df0d6055c9ec873ecca22d0e95a2ffb6/research/absolute-shtuka-projective-thin-saturated-interval-program.md). Fix positive masses p_i on the old occupied rows, summing to one. Let C be their energy, H=Σ p_i log i their mean log height, l_i=p_i/φ(i) their slope widths, and L=Σ p_i(log(l_i/2)−1) their mean log absolute slope. Give a previously absent row j mass e, scaling all old masses by 1−e. Then the exact expansion at e=0 is
```
C(e) = C + 2e log(j/J*) + e² log e + O(e²),
J* = exp(C + 1/2 − H − L).
```
So a minimizing profile must contain every allowed positive integer row j≤J*. Equality j=J* is not a neutral first-order case: the new row strictly improves the energy. The first-order test is independent of the new row's totient. This does not say that every row above J* is absent.

## Proof and jump

Let B=H+log j+L. Conditional on both points being old, shrinking all their centered intervals shifts their log determinant mean by log(1−e), and hence the old-old contribution is (1−e)²[C+log(1−e)]. Conditional on a cross pair, integrate the log kernel first on any old centered interval. Its average at a slope z near the center differs from the z=0 value by O(z²): its derivative at zero vanishes and its second derivative is bounded there by a constant depending only on the old interval length. Holding the old packet and row j fixed, the new slopes are O(e), so the cross contribution is 2e(1−e)[B+log(1−e)+O(e²)]. Finally the new-new contribution is exactly e²[log e +2log j−log φ(j)−3/2] by the uniform interval integral. Expansion gives the claimed slope and singular curvature.

On this slice, add a tunable linear price 2λe for the new row. The derivative at the zero endpoint changes sign at λ₀=−log(j/J*). But the actual transition, at which zero first ties a nonzero global optimum, is strictly higher:
```
λ_c = max_(0<e≤1) [C−C(e)]/(2e) > λ₀.
```
Indeed the quotient tends to λ₀ at zero and is strictly larger for small positive e because of −e log e. Continuity gives a positive maximizer. At λ_c the endpoint e=0 is a strict local minimum, and it coexists with a positive-mass optimum; no branch of global positive optima can approach zero at this transition. Just below λ_c there are both a local minimum at zero and a better nonzero configuration. This is an exact failure of convex optimization on the strip mass simplex, observable already on one slice. In particular, a positive insertion derivative does not certify that dropping a row is safe.

Example using only row 1 initially: C=−3/2, H=0, L=−1−log 2, so J*=2. Adding row 2 has zero linear cost but strictly lowers the coefficient for sufficiently small mass; [the exact two-row minimizer](https://github.com/eliottcassidy2000/math/blob/5f7eb6d033ba46c33fa2747c30c34fec5ff134ce/research/absolute-shtuka-projective-fixed-strip-two-row-optimum.md) is consistent with it.

Here the [marked lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) distinguishes the row height from its totient cap; the [local update vs. global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) distinction separates instability under a small insertion from comparison of full minima; and [shared witnesses across scales](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) is realized by retaining the common slope center in all cross terms. The result constrains future strip certificates but does not evaluate the unrestricted strip infimum.
