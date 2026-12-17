# A compact atom-free twin window with arbitrarily slow inverse loss

[Littlewood's distributed-order window](https://github.com/eliottcassidy2000/math/blob/553dd1014cab558bf86b8a072a21570b11cf13b1/research/littlewood-hardy-littlewood-compact-logarithmic-window-near-linear.md) recovers the normalized count with loss ε log(2/ε). The logarithm is sharp for that window, but **not** a barrier to designing a compact positive window. For any nondecreasing L(x)≥1 tending to infinity, and any fixed aperture H>0, there is a positive-density, atom-free kernel supported on [0,H] whose count error, from sup window error ε and negligible old history, is O(ε L(1/ε)). For example one may prescribe log log(3+x), or any slower diverging factor. The chosen window is fixed before ε is known. No atom-free L¹ kernel can attain a uniform O(ε) inverse on all monotone count models.

## Sparse clock and its complementary kernel

Choose rates λ_n with λ_1≥2, λ_(n+1)≥2λ_n, and L(λ_n)≥n. Set
```
Φ(z)=Σ_(n≥1) z/(z+λ_n),          Re z>0.
```
For x≥1, Φ(x)≤L(x)+2: count rates at most x, then bound the remaining geometric tail. Also Φ(x)→∞. For v>0 let S_v be the sum, over n, of independent compound Poisson processes at time v with rate one and exponential jump law of rate λ_n. It is finite almost surely because E S_v=vΣ1/λ_n<∞. Its probability law is absolutely continuous: the first n clocks all have zero jumps with probability e^(−nv); conditional on at least one jump in those clocks, their sum has a density, and convolution with the remaining independent sum preserves absolute continuity. Thus P(S_v∈du) has no atom, and its Laplace transform is exp(−vΦ(z)).

The positive potential measure ∫_0^∞ P(S_v∈du)dv has transform 1/Φ(z). Tilt its density by e^(−u) to obtain k. The complementary kernel is
```
j(u)=e^(−u) Σ_n e^(−λ_n u).
```
Its Laplace transform is Φ(1+s)/(1+s); that of k is 1/Φ(1+s). Both are integrable and j*k=e^(−u) on u>0. In particular e^u j(u) decreases.

## Compact cutoff does not create a blind frequency

Take K=1_(0,H)k, G=K*f, T=j*(1_(H,∞)k), R=(D+1)T. For x>H,
```
e^x T(x)=1−∫_0^H e^(x−u)j(x−u) e^u k(u) du.
```
The integral decreases, so e^x T is nondecreasing from its zero values before H, and never exceeds one. Distributionally R is a positive measure on [H,∞), and its mass is Φ(1)∫_H^∞ k<1. The strict inequality follows from positive potential mass arbitrarily near zero: for small v its mean is <H/2, hence it lands below H with probability at least 1/2. The variation of e^x T is bounded by one, so R has an exponential moment. For a small κ>0 its e^(κx)-weighted mass is still <1. Thus M=δ_0+R+R²+⋯ has finite weighted mass. The exact identity is
```
f=M*(D+1)j*G,     K̂(ω)=(1−R̂(ω))/Φ(1+iω).
```
In particular there are no blind frequencies. The argument uses a *positive* delayed kernel; it is not just a formal division by a nonzero Fourier transform.

## Quantitative and sharp

Let B_h=h^(−1)1_[0,h]. Since j decreases and
```
(1/h)∫_0^h j(u)du ≤ Σ_n min(1,1/(hλ_n)) ≤ 2 Φ(1/h),
```
the weighted L¹ norm of B_h*(D+1)j is O(Φ(1/h)). For the derivative part use the difference [j(u)−j(u−h)]/h, extending j by zero to negative arguments. Its weighted integral is bounded by 2h^(−1)∫_0^h e^(κu)j(u)du plus h^(−1)(e^(κh)−1)∫_0^∞e^(κu)j(u)du. Convolution with M preserves this quantitative bound. The left and right h-means of f near t are therefore O(ε_eff Φ(1/h)), where ε_eff includes the old-history bound multiplied by an exponentially small tail factor. Monotonicity of the underlying count and the bounded log derivative of its benchmark give |f(t)|≪h+ε_eff Φ(1/h), by sandwiching with these two one-sided means. Set h=ε_eff. For the actual prime-count normalization f(t)=A(e^t)/V(e^t)−1, a polynomial old-history bound suffices, and G→0 is equivalent to f→0 and to the established subquadratic triangle-deficit target.

For this specific window the sharper rate O(ε_eff Φ(1/ε_eff)) is attained in order by synthetic increasing counts. Indeed |Φ(1+iω)| is comparable to Φ(|ω|) for large |ω|: rates up to |ω| give a bounded-below real contribution each and the remaining magnitudes have bounded sum by lacunarity. The same count controls Φ on the real line. Thus the bounded-away-from-zero numerator 1−R̂ gives |K̂(ω)| comparable to 1/Φ(|ω|). On a monotone perturbation f=c cos(ωt)/ω at late t, the window error is of order 1/[ω Φ(ω)]. Lacunarity implies Φ(ω Φ(ω)) is comparable to Φ(ω): at most O(log(2+Φ(ω))) additional rates enter. This gives the matching lower scale. Integer rounding at sufficiently late times is negligible. More generally the Riemann–Lebesgue lemma on the same perturbations rules out a uniform linear inverse for every fixed compact L¹ kernel.

## Scope

Each twin start has a bounded nonnegative weight after exchanging the sum and the compact integral (for fixed X sufficiently large), with vanishing recent-edge cumulative kernel and no latest-count atom. The [two-directed taper](https://github.com/eliottcassidy2000/math/blob/c20843dd8383137aac3d04852fab5b181c1d8f1a/research/hardy-littlewood-two-directed-tapers-local-square-root.md) removes old history by paired endpoint data instead; that is not asserted here. The [mean-power version](https://github.com/eliottcassidy2000/abstract-structures/blob/a526f1b0306289c106b22104050e1728c01eea45/abstract-concepts/hardy-littlewood-compact-window-sharp-mean-power-inverse.md) distinguishes the norm of a read error from its inverse; this note treats sup error. More singular recent weights improve inverse stability, not the available prime-number estimates. Cancellation for actual twin primes remains open.

AI-assisted derivation.
