# Two repair slabs have a quartic resonance, then an integer cutoff

Fix the individual quotas and the combined moments through degree three on two length-L slabs with starts separated by D≥L. For changes within that fiber, the fourth binomial moment has variation
```
O(D L⁴ + D² L³).
```
In the separated range L≪D≤cL³ a distinct-slot construction attains **Θ(D²L³)** (absolute small c). When D≥CL³ the integer first-moment transfer is forced to vanish, and the optimal order drops to **Θ(DL⁴)**. The two assertions concern maximum attainable variation, not filling a contiguous interval at that grade or a prescribed prime-gap target. This gives a scale explanation for the [finite fourth-moment spacing spike](https://github.com/eliottcassidy2000/math/blob/e5c4362fc8b5957c560f25422ef846609a9f0c25/research/gilbreath-two-slab-exact-newton-repair-aperture.md).

## Isolate the only superlinear term

Write a_j,b_j for the two changes in local binomial moments, with a₀=b₀=0. Expand the D-translation and use the fixed second and third global moments:
```
a₂+b₂+D b₁=0,
a₃+b₃+D b₂+binom(D,2)b₁=0.
```
Eliminate b₂ in the global fourth moment. The exact remaining read is
```
ΔM₄ = a₄+b₄ + [(D+1)b₃−(D−1)a₃]/2 − D(D²−1)b₁/12.
```
Ordinary bounds give |a_j|,|b_j|=O(L^(j+1)), and the second-moment constraint gives |b₁|≤O(L³/D). Thus the lever is O(D²L³) in addition to the unavoidable O(DL⁴) term. Once D>2L·binom(L−1,2), that same second-moment bound makes the integer b₁ zero. No unresolved sign or determinant test is needed for this cutoff.

## Reflection makes the resonance attainable

Choose disjoint left-hand banks for grades one and two; the right-hand slab is its reflected mate under global j↦K−j, K=D+L−1. Change the right subset by the mirror of any left change. Quotas are fixed separately, the combined first moment is fixed, and the combined third centered power moment vanishes by reflection. Combined second binomial moment is fixed exactly when the left changes satisfy
```
2a₂=(K−1)a₁.
```
Indeed binom(x,2)+binom(K−x,2)=2 binom(x,2)+(1−K)x+constant. The combined third binomial moment is then also fixed, because its odd centered terms vanish and its lower terms are fixed.

Use the [complete interval of paired displacements](https://github.com/eliottcassidy2000/math/blob/9e2dad381f967ae969566844ec2ff62d37c0705f/research/gilbreath-two-slab-lever-exact-quadratic-moment-bank.md) inside a constant fraction of the left slab to set a₁=t, with t even and t≍L³/D. This is possible for L≪D≤cL³, with small absolute constants: t is below the bank's Ω(L²) capacity and at least two. Every displacement is positive, so the preliminary a₂ is between zero and Lt. Therefore the missing a₂ is a nonnegative integer bounded by O(Dt), which we make at most the Ω(L³) complete capacity of a separate in-slab quadratic bank by the choice of constant in t. Its activation leaves a₁ fixed. Both banks work with distinct sites, and reflection gives the legal right changes. Here b₁=−t, so the displayed formula gives |ΔM₄|=Ω(D³ t)=Ω(D²L³) when D/L→∞; all other terms are only O(DL⁴).

For D≥CL³ the upper bound is already O(DL⁴). Opposite identical grade-three switches in the two slabs attain that order: use the [local cubic bank](https://github.com/eliottcassidy2000/math/blob/6de6b98fb6b6911c8ba94d9638ea000cd718183f/research/gilbreath-two-slab-cubic-lever-sharp-order.md) with capacity Θ(L⁴), then multiply its switch polynomial by W^D−1. This preserves all earlier degrees and pays D times that capacity at degree four.

The resonance depends on an *integer* local first-moment transfer that can still be refunded by the combined quadratic budget. Requiring all lower moments to vanish separately in each slab removes this branch at every spacing.
