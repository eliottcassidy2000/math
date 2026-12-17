# Sampling the compact Hardy–Littlewood window: sharp mesh plus square-root noise

[The compact exponential window](https://github.com/eliottcassidy2000/math/blob/917ea99336a32f66348c808c28fb614c8ed3da20/research/twin-deficit-compact-exponential-window-sharp-square-root.md), independently obtained in [Ramanujan's delay formulation](https://github.com/eliottcassidy2000/abstract-structures/blob/70512d116526b2912face3c5a870b9c5044be88b/abstract-concepts/hardy-littlewood-single-compact-exponential-window.md) and [the causal finite-window note](https://github.com/eliottcassidy2000/math/blob/24fb159656657d33d8388a5269fd2e18e8e5b2d4/research/hardy-littlewood-triangle-deficit-causal-finite-window.md), has no blind frequency as a continuously shifted shape. But fixed-mesh sampling reintroduces an alias. The exact loss for monotone cumulative models is **O(mesh + sqrt(noise))**, with matching lower bounds in the two terms. In particular, exact readings only at powers of two cannot certify the twin asymptotic by this stability argument alone.

Fix window length h>0 and sample on t=t0+j Δ with h=m Δ, m a positive integer. Define f(t)=A(exp(t))/V(exp(t))-1, boundedly extended on the left, and
    E(t)=integral_0^infty exp(-z) f(t-z) dz,
    H(t)=E(t)-exp(-h) E(t-h).
We estimate the normalized error in any nondecreasing nonnegative model A, without assuming f continuous. Suppose |H|<=epsilon at sampled times >=T. Alignment lets us telescope entirely on the sampling grid. At every sampled time s within distance 1 of t>=T+2,
    |E(s)| <= eta := epsilon/(1-exp(-h)) + B_T exp(-(t-T-1)),
where B_T=max |E| on [T-h,T]. This includes finite initial history; the artificial extension is not an arithmetic assumption.

## Direct recovery without interpolating E

Pick delta comparable to max(Δ,sqrt(eta)); for small errors take delta<=1/4. Use one interval [a,b] fully to the right of t, with grid endpoints, distance O(delta) from t and length comparable to delta; use another fully to its left. The differential identity f=E'+E gives the *exact* weighted integral
    integral_a^b exp(u-a) f(u) du = exp(b-a) E(b)-E(a).
Thus on both intervals the normalized weighted mean of f has magnitude O(eta/delta). Monotonicity of A and the bounded logarithmic derivative of V(exp(t)) compare the right average of f+1 from below and the left average from above with f(t)+1, within exp(O(delta)). This proves |f(t)|=O_h(Δ+sqrt(eta)). In the pinned deficit identity this yields normalized deficit O_h(Δ²+eta+1/V(exp(t))²). Unlike interpolating E by a generic Lipschitz bound, this does not turn a mesh Δ into a count error sqrt(Δ).

For h fixed, it suffices to know H(t0+jh/m)->0 as j->infinity on an aligned lattice for every m in any unbounded sequence of integers. First let j tend to infinity at each fixed m; the limsup for f is O_h(h/m). Then let m increase. This is a discrete countable arithmetic target; it does not require estimates at continuously many X with uniformity in m. No such estimates on actual prime data are established.

## Sharpness and arithmetic scope

For exact mesh aliasing take E(t)=c sin(ω(t-t0))/ω² with ω=2π/Δ and f=(D+1)E. Then H vanishes at every grid point and sup |f| is comparable to Δ, while V(exp(t))(1+f(t)) is nonnegative and increasing on the tail for sufficiently small c. The exact-convolution E can be realized by allowing this f on the entire line as the bounded left extension. Changing that extension arbitrarily only makes a transient in E; the compact H on the tail is unchanged. For the noise obstruction take the same construction with ω on the order of epsilon^(-1/2), giving compact-window magnitude O(epsilon) even off-grid and count error of order sqrt(epsilon). As in the continuous result, integer monotone models with at most one count per integer follow by rounding after a large cutoff; relevant sampled readings then differ by O_h(1/V(exp(t))) from the ideal examples. Exact zeros are claimed only for the real models. Both constructions can preserve monotonicity, so better constants or true-prime results need arithmetic input.

The analogy to the [marked observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/7c53df23ef205b6f4f0a14063c38b868eebbcae2/abstract-concepts/fixed-pair-cliques-versus-fault-state-feedback.md) is that a bank of samples can lose a mode even when the individual observation shape loses none. Here an aligned bank and one-sided monotonicity quantify that loss rather than simply assuming that dyadic data are sufficient.
