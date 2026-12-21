# Rounded Collatz lower grids are complete, with an exact mesh-to-intercept shift

Use the [exact scalar survival coordinate](https://github.com/eliottcassidy2000/math/blob/4c7805a764cf21dfb8a95519c418570663e58d15/research/hardy-collatz-envelope-exact-scalar-rate.md), initialized at b, with maps E(x)=x/2 and O(x)=(3x+1)/2. A word survives when every nonempty prefix remains strictly above b. Let N_t(b) count these words; the rate is r(b)=sup_t (N_t(b)/2^t)^(1/t) by monotone concatenation. This is the continuous envelope, not integer Collatz.

## A time-uniform precision transfer

Round each update down to the absolute mesh δℤ, without capping the height. The initial b need not lie on the mesh; it is read exactly. Let N_t^δ(b) be the resulting survivor count. For 0<δ<1/4, put b'=(b+2δ)/(1−4δ). Then for every t,
```
N_t(b') ≤ N_t^δ(b) ≤ N_t(b).
```
The upper bound is monotonicity. For the lower bound use the affine comparison ψ(x)=(1−4δ)x−2δ, for which ψ(b')=b. Both branches satisfy F(ψ(x))−ψ(F(x))=δ exactly, by direct substitution. Hence floor(F(ψ(x))/δ)·δ ≥ ψ(F(x)). Induction dominates the transformed higher-intercept path at every depth. In particular the rounding cost is a fixed change in intercept, not an error that compounds with the depth. The slope and shift are minimal among this affine-template proof when paying a whole δ on both branches: writing ψ(x)=(1−η)x−d, the even branch needs d/2≥δ and the odd needs η/2−d/2≥δ.

The up-rounded uncapped mesh has the symmetric companion bound when b>2δ. Put b''=(b−2δ)/(1+4δ) and χ(x)=(1+4δ)x+2δ. Then χ(b'')=b and χ(F(x))−F(χ(x))=δ on both branches. Induction gives N_t(b) ≤ N_t^(up,δ)(b) ≤ N_t(b''). Thus there is a two-sided finite-depth bracket, in which the rounding uncertainty is at most a fixed horizontal displacement in the intercept. The upper inequality uses no finite-height cap.

## Finite-state completeness

Let the meshes be nested dyadic, with spacings δ_j→0 and caps H_j→∞ that are mesh points. Round down and cap, still killing at b and allowing the initial b as a one-off state. All finite-grid rates are certified lower bounds because every rounded state is below the actual height. Refinement and increasing the cap can only add survivors.

Conversely, fix a depth t. Every word counted by N_t(b) has a strict finite margin over b. By continuity a sufficiently fine mesh preserves the prefix inequalities for all those words, and a sufficiently high cap leaves their finitely many heights unclipped. Concatenate any number of the N_t(b) words: the first block starts at b, each surviving endpoint is strictly greater than b, and the same rounded update is monotone. These grid counts therefore have rate at least (N_t(b)/2^t)^(1/t). Taking the supremum over t proves that the finite down-rounded grid rates increase to r(b). This complements the explicit [3/4 lower-grid certificate](https://github.com/eliottcassidy2000/math/blob/389b91d7755af918cf4eb58b7a58f3d86be9070d/research/shannon-collatz-continuous-exponent-lower-intercept-three-quarters.md): if a strict slower rate holds, some finite grid really can witness it. No quantitative cap or grid size for that strict witness follows from the argument.

## Exact finite-depth fineness at a dyadic intercept

A word's affine prefix updates have numerator form (3^o·b+C)/2^j with integral C≥0. If b has denominator 2^a, the uniform mesh 2^(-a−t) represents every prefix exactly up to depth t; a cap at least (3/2)^t·(b+1) cannot clip them. Separately, a finite contracting prefix cutoff b=C/(2^j−3^o) has odd denominator in lowest terms. Thus a nonintegral dyadic b cannot sit on any finite first-hit cutoff, and, up to depth t, every cutoff lies at distance at least 2^(-a−t) from that b. Infinite-depth behavior need not have any comparable gap.
