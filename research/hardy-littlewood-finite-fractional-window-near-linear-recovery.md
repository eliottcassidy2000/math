# A finite Hardy–Littlewood window can recover the count at any exponent below one

[The compact exponential window](https://github.com/eliottcassidy2000/abstract-structures/blob/70512d116526b2912face3c5a870b9c5044be88b/abstract-concepts/hardy-littlewood-single-compact-exponential-window.md) gives square-root recovery of the normalized twin count; [the smooth overflow kernel](https://github.com/eliottcassidy2000/math/blob/f3072703f7c073a53ee9483a035d0b96d57361fa/research/gilbreath-overflow-optimal-noisy-inverse-and-single-twin-window.md) loses a cube root. A finite **integrably singular** causal window lowers the derivative loss to any order 0<β<1 and gives the sharp exponent 1/(1+β). This provides an alternative equivalent arithmetic test, not a proof of its cancellation.

Let A(X) count twin primes and V(X)=2C₂∫₂^X du/log²u. Put f(t)=A(e^t)/V(e^t)−1 for sufficiently large t, extending it by zero below a fixed onset. Fix H>0 and 0<β<1. The one window is
```
G(t)= ∫_0^H e^(−z) z^(β−1) f(t−z) dz / Γ(β).
```
Then G(t)→0 iff the full twin asymptotic, equivalently the [triangle deficit bound](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md), holds. More quantitatively, if readings on [t−L,t+1] are bounded by ε, the normalized count error is
```
|f(t)| ≪_(β,H) [ε + (1+t²)e^(−cL)]^(1/(1+β))
```
when the bracket is small and t is large. One may take any fixed c<1, with constants depending on c as well. Each measurement is past-only of length H; the recovery uses nearby readings on both sides of the target time to distinguish either sign of count error. The normalized triangle deficit is bounded by the square of this error up to the existing O(V(e^t)^(-2)) discrete term.

## A positive delayed inverse

Write g_α(z)=e^(−z) z^(α−1)1_{z>0}/Γ(α), and p=g_β 1_{z>H}. Causal convolution gives G=(g_β−p)*f. The beta integral gives g_(1−β)*g_β=e^(−z)1_{z>0}, the fundamental kernel for D+1. For z>H the tail convolution is
```
(g_(1−β)*p)(z) = e^(−z) F(z),
F(z) = [Γ(β)Γ(1−β)]^(−1) ∫_(H/z)^1 u^(β−1)(1−u)^(−β) du.
```
Here F extends continuously by zero through H, increases to one, and is absolutely continuous. Therefore r=(D+1)(g_(1−β)*p)=e^(−z)F'(z) is a **nonnegative** integrable kernel on [H,∞) with ∫r≤e^(−H). More generally its exponential moment ∫e^(cz)r≤e^(-(1−c)H)<1 for c<1. The positive resolvent R=Σ_(k≥0)r^{*k}, including the unit point mass at zero, has a finite exponential moment. In distributions,
```
f = (D+1)(g_(1−β)*R*G).
```
All convolutions against f are justified by its at-most-quadratic growth and the exponential tails; the delayed residual in the geometric series tends locally to zero, also by its support moving to the right. This also shows there are no blind real log harmonics: |(1+iω)^β Ghat_kernel(ω)| = |1−rhat(ω)| lies between 1−e^(−H) and 1+e^(−H).

## Quantitative recovery on monotone counts

Average f against a nonnegative forward or backward test bump of integral one and width δ≤1, with derivative L¹ norm O(1/δ). The L¹ norm (also with a fixed exponential weight e^(cz), c<1) of the corresponding smoothed inverse kernel is O_(β,H,c)(δ^(−β)). Indeed split g_(1−β) at δ. Its mass below δ is O(δ^(1−β)), so differentiating the bump costs O(δ^(−β)). On the rest, differentiate the gamma kernel, including its cutoff jump at δ; its total variation is O(δ^(−β)) with the same exponential weight. Convolving with R preserves the bound. Thus each local mean of f is O(δ^(−β)[ε+(1+t²)e^(−cL)]), using the exponential tail for earlier readings and f=O(1+t²). Since A is nondecreasing and log V(e^t) has bounded derivative, forward/backward bumps give opposite one-sided bounds for f(t) with additive O(δ) once the error is small. Choose δ as the bracket to the power 1/(1+β). Conversely if f→0 then its finite weighted window tends to zero.

Sharpness in monotone count models follows by taking f(t)=c₀ cos(ωt)/ω with c₀ small: the count remains increasing, its fluctuation is of order ω^(-1), and the response amplitude is of order ω^(-(1+β)) by the nonvanishing multiplier estimate. Exact floor rounding produces an integer monotone model with at most one increase per unit of the integer height once t is large; its O(1/V) normalized error is negligible at sufficiently late peaks. Thus the gain over square-root stability comes from the singular but integrable endpoint weight, not an unproved property of primes.

Archive parallels: the [paired inverse Mellin wedges](https://github.com/eliottcassidy2000/math/blob/554af7ca88a343aa1b0a099438553c9d9e0afefb/research/hardy-littlewood-inverse-paired-endpoint-frequency-gain.md) distinguish which endpoint multiplier survives; the [root-conditioned Chowla reduction](https://github.com/eliottcassidy2000/math/blob/795ad775e74b64bda13b8f2ffb7cdfef1b55d1ed/research/hardy-littlewood-twin-deficit-from-root-conditioned-chowla-level.md) addresses a separate genuinely arithmetic cancellation input; [the K44 seam read](https://github.com/eliottcassidy2000/math/blob/c0fb9b6ab1a9b2ee5537f3df58a34900c179d8f8/research/k44-rectangle-perimeter-lattice-seam-and-fault-distance.md) is a different comparison where a previous projection loses a marked direction. None of these arguments estimates the new fractional window on actual twins.
