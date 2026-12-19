# A single exposed chord corner defeats exact zero-circle cancellation

The attached [Gui–Hu–Hu–Li paper](https://arxiv.org/html/2612.03646v1) uses the vanishing of the Fourier transform on a nonzero frequency circle as its Schiffer observable. Its reported noncircular examples are smooth. The chorded Young-board construction suggests asking what happens if the chord or staircase is taken literally, rather than smoothed. A direct calculation isolates an obstruction: **a bounded convex planar domain that agrees with a genuine wedge near an exposed vertex has no Fourier zero circle.** In particular, this applies to every convex polygon and to the quarter-disk/chord cap. It does not rule out smooth Schiffer domains.

Let v be the vertex, and e₁,e₂ independent unit vectors along the two inward rays. Choose an outward unit normal n strictly inside the normal cone. Then n·e₁,n·e₂<0 and v uniquely maximizes n·x on the closure. For a fixed k>0 use the complex exponential vector
```
z_t = k(sinh(t)n + i cosh(t)n^⊥).
```
It has z_t·z_t=−k². If the real Fourier circle vanished, the entire one-variable function θ↦∫Ω exp(ik(cos θ,sin θ)·x)dx would vanish on real θ and hence everywhere. The vectors z_t occur on that complex parameter curve, by taking the real direction n^⊥ and choosing the sign of the imaginary angle appropriately.

Instead translate by −v. Integration over the infinite wedge parameterized by s e₁+u e₂ for s,u≥0 gives exactly
```
|det(e₁,e₂)| / [(z_t·e₁)(z_t·e₂)].
```
The denominators have strictly negative real parts and magnitudes comparable to e^t, so the expression has magnitude comparable to e^(−2t). Replacing the wedge by Ω−v changes this by O(exp(−c sinh t)). In fact they agree inside a ball about zero; on the wedge n·x≤−c₀|x| by strict interiority of n, and the integral outside that ball has exponential decay. The domain lies in the wedge by the two supporting rays, so the same tail estimate applies immediately. Thus the transform, divided by exp(z_t·v), is nonzero for all sufficiently large t. This contradicts exact zero-circle cancellation.

A circular arc meeting a chord does not literally agree with a wedge, so it needs one additional limit argument: if v is one of its two genuine corners and n is strictly in its normal cone, scale by sinh t after translating v to zero. The dilated indicators converge almost everywhere to the tangent wedge (by convexity and the definition of the tangent cone), and exp(−kc₀|x|) dominates the absolute integrands. The scaled integral tends to the nonzero tangent-wedge expression with z=k(n+i n^⊥). Hence the same obstruction applies to a circular segment cut by a proper chord, even without straight rays on both sides of the corner. The argument works for any bounded convex planar corner with two distinct tangent directions.

This is an exact difference between lattice- or path-count comparisons and the Fourier zero-circle test: exchanging an arc for a chord may preserve a discrete readout in a given model, but a unique exposed corner leaves a nonzero complex-frequency contribution. The step to try on a smooth approximation is to track the rounding scale relative to the continued frequency, rather than treating Hausdorff closeness as preservation of the zero.
