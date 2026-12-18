# Why the forward-window absolute Bessel kernel has a degree-nine barrier

The [one-window Banach proof route](https://github.com/eliottcassidy2000/math/blob/1defc8222789be07de1a17442c8618ec380baab1/research/selberg-real-degree-nine-one-window-banach-gaussian-proof.md) for [Shaibat's Selberg problem](https://hexagonmath.org/2612.03803v1) uses a different representation than the marked Hilbert/Schur reconstruction. Here is a necessity result for the former method, including fractional derivative savings. It is **not** a lower bound for the Selberg class or a refutation of the Hilbert construction.

## Architecture and sharp loss

Fix d>2, a prime-window exponent 0<h<1, and power weight r^(−U) with U=dβ. Assume U<d and require a pointwise power decay guarantee from the sampled-prime operator in this weighted norm. At x=(Lr)^d, use a nonnegative probability distribution D_r on forward prime radii r_p=p^(1/d)/L with x<p≤x+C x^h; the sampler is zero only on the initial region of small radii. Assume the real window coefficient cap O(log x / x^h) per prime. This lets each prime remain stable, but prevents mass concentrating at much smaller scales. More precisely the upper-bound sieve on the shortened interval (x,x+εx^h] makes the mass there O(ε), with a constant uniform for every fixed sufficiently small ε and large x. Hence for δ=x^(h−1), a positive fraction of the mass has relative shift ≳δ, while all shifts are O(δ); the mean relative shift is ≍δ.

Put a=(d−1)/2 and γ=U−(d+1)/2. The normalized weighted absolute-kernel cost at δ_r has the radial scaling r^(2U−d) times
```
J(δ) = ∫₀∞ z^(d−1−U) |Ω_d(z) − ∫Ω_d((v/r)z) dD_r(v)| dz.
```
For γ>0, its exact scale up to constants is δ^min(γ,1), with an extra log(1/δ) at γ=1.

For the upper bound, use the [Bessel asymptotic and differentiated asymptotic](https://dlmf.nist.gov/10.17), splitting at z=1 and δ^(−1). For z≥1 the difference is O(z^−a min(1,δz)); near zero it is O(δz²). For the lower bound choose fixed small ε₀ so every phase displacement at z≤ε₀/δ is smaller than a fixed fraction of a period. The derivative Ω_d′ has fixed sign and size ≫z^−a on subintervals of fixed positive length in each period, leaving room for every displacement. On those subintervals the kernel difference has size ≫z^−a·δz by the positive mean shift. Integrate over ε₀/(2δ)≤z≤ε₀/δ for γ<1; over all good intervals from a fixed large constant to ε₀/δ for γ=1; and over one fixed good interval for γ>1. If γ≤0, the absolute integral diverges: for each fixed window the leading trigonometric polynomial has distinct frequencies at r and the finitely many selected prime radii. Its mean square on dyadic long intervals tends to a positive constant, and its amplitude is bounded, so its mean absolute value is bounded away from zero. The lower-order Bessel remainder cannot change that divergent tail. These are estimates on the absolute variation norm, not a signed test against Gaussians.

## Optimize the two separate constraints

The pointwise power-decay requirement from D alone forces β<h. Indeed an upper-bound sieve gives at most O(x^h/log x) available primes, so some sample has weight ≫log x/x^h. Test the corresponding coefficient on a unit-norm atom at radius r, whose mass is r^U. Conversely the cap gives the matching polynomial upper estimate. This only addresses the D-based pointwise proof, not cancellations after a later inverse.

Uniform boundedness of the absolute difference operator for fixed L as x→∞ requires
```
2β−1 ≤ (1−h) min(γ,1),
```
with strict inequality at γ=1 due to the logarithm. For γ≥1 we get β<2/3 from h>β, while d(2β−1)≥3, so d>9. For 0<γ<1 put T=2β−1>0. Substituting h>β gives
```
4T < (1−T)(dT−1),  hence d > 4/(1−T)+1/T ≥ 9,
```
the last minimum occurring only at T=1/3 (or by Cauchy–Schwarz). Thus **no fractional-Hölder interpolation or nonnegative capped reweighting within this one-window absolute-variation framework reaches d≤9**. For d>9 the linked proof route chooses h=2/3 and (d+3)/(2d)<β<2/3. The role of published short-interval occupancy in that route is distinct from this obstruction, which uses only an upper-bound sieve and the cap.

The published [Baker–Harman–Pintz lower count](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31) fixes the occupancy premise for the separate [marked Schur route near d=80/19](https://github.com/eliottcassidy2000/math/blob/10159366985f35f79cb8d32495ed4263f8d3c1e1/research/heraclitus-selberg-marked-reconstruction-bhp-endpoint-80-over-19.md). It does not remove the absolute-tail barrier above. The comparison is about the retained norm, not the underlying prime set: a sharper capped average cannot recover Bessel phase cancellation that total variation has deliberately discarded.
