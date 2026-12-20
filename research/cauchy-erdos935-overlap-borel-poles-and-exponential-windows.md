# Borel poles and exponentially small truncation windows for the overlap profile

The [all-order phase reflection](https://github.com/eliottcassidy2000/math/blob/ceb15c3e0784336bdfd6b803f73fb324cfd24222/research/hadamard-erdos935-overlap-zero-reflection-all-orders.md) can be complemented by an explicit Laplace kernel and a uniform, increasing-order remainder. On each interval a=h+t, use N=floor(2πh) Bernoulli terms in the centered profile F(a). The zeros of the resulting explicit truncation are within O(h^(5/2) exp(−2πh)) of the two exact profile zeros. For the actual centered prime-block sign an additional O(h² X exp(−cE(X))/k) phase error remains. This does not assert a unique crossing in discrete data.

## Exact Laplace kernel at a frozen phase

For b=1 or 1/2, let u={a/b}. The periodic integrand in I_b(a)=a∫_(a/b)^∞ B₁({s})s^−2 ds gives, after shifting to y≥0, the transform
```
H_(b,u)(v) = b² v · [∫_0^1 exp(−bvy) B₁({u+y}) dy] / (1−exp(−bv)).
I_b(a)     = ∫_0^∞ exp(−av) H'_(b,u)(v) dv.
```
Indeed use (a/b+y)^−2=∫_0^∞ w exp(−(a/b+y)w) dw and set w=bv. The integral is absolutely convergent, and H(0)=0 because the Bernoulli sawtooth has mean zero; integration by parts removes the factor a. The phase is held fixed in this representation. Since a and a+1 use the same phases, the exact Laplace kernel for F(a)=J(a)−J(a+1), J=2I₁−I_(1/2), is

    (1−e^(−v)) [2 H'_(1,t)(v)−H'_(1/2,{2t})(v)].

At v_j=2πij/b, j≠0, the [Bernoulli Fourier coefficient](https://dlmf.nist.gov/24.8) in the numerator integral is −exp(2πij u)/(2πij). The residue of H at v_j is therefore −exp(2πij u), and its derivative has a double pole with leading coefficient +exp(2πij u). The outer factor cancels one order for both b values. At the nearest pair v=±2πi only b=1 contributes, giving nonzero simple-pole residues 2exp(±2πit). Thus the centered profile reduces the pole order, but does not move the nearest singularities inward or outward. This locates the analytic scale behind the formal coefficients without evaluating the original integral for a<0.

## Uniform truncation and the sign window

After N integrations by parts, with x=a/b,

    I_b(a) = −a Σ_(j=1)^N B_(j+1)({x})/((j+1)x^(j+1))
             + a ∫_x^∞ B_(N+1)({s}) s^(−N−2) ds.

The Fourier bound sup|B_(N+1)|≤2(N+1)!ζ(N+1)/(2π)^(N+1) bounds the remainder by O((a/x) N!/(2πx)^N). For both a=h+t and a+1, x≥h, so with N=floor(2πh) Stirling gives O(√h e^(−2πh)), uniformly on the full phase interval. The same estimate holds for the derivative of the remainder within each smooth half interval: differentiating produces the old bound divided by a and one lower-limit term bounded by (N+1)/a times the old bound. Thus the truncated function keeps the slope comparable to h^−2 on the two fixed root neighborhoods. Existence, local uniqueness and the stated root displacement follow by monotonicity and the intermediate value theorem. Uniform approximation also preserves signs away from those neighborhoods.

Combine this with [Hadamard's finite prime-block remainder](https://github.com/eliottcassidy2000/math/blob/1d6ab9e481463e8bd78c3e0b3c99d143030a6c77/research/hadamard-erdos935-finite-block-overlap-cusp-drift.md), dividing by width k and by the profile slope. In particular when h is comparable to E(X), both phase errors are exponentially small in E(X), up to polynomial factors. This is an increasing-order statement about the explicit profile truncation, not a uniform bound on truncating the *implicit root's* Taylor series.

## Archive moves

- [Two humps and one resurgent series](https://github.com/eliottcassidy2000/math/blob/e155b60494377728f629e4adf2f4665de9eda965/07-reflections/the-two-humps-are-one-resurgent-series.md) separates a common formal series from its actual remainder. Here a frozen periodic phase gives the exact Laplace kernel.
- [Bernoulli boundary detector](https://github.com/eliottcassidy2000/math/blob/e155b60494377728f629e4adf2f4665de9eda965/05-knowledge/results/forest_20260926_bernoulli.md) warns about a lost jump value. Here Fourier integration is legitimate across a measure-zero sawtooth discontinuity; no pointwise endpoint convention is inferred from it.
- [Growing-shift beta saddle](https://github.com/eliottcassidy2000/math/blob/e155b60494377728f629e4adf2f4665de9eda965/05-knowledge/results/mrb_euler_growing_shift_beta_saddle_20261210.md) keeps a moving sign window separate from the analytic approximation. Here a second, arithmetic error remains even with the optimized analytic terms.

## All phase differences converge, but neither formal zero phase does

[Parmenides's parallel kernel](https://github.com/eliottcassidy2000/abstract-structures/blob/41275a128b1b5b003be12ff1b8724cae5af4c822/abstract-concepts/erdos935-overlap-exact-borel-kernel.md) puts the expansion parameter at z=1/(h+1). Write q=h+1, so the shifted kernel is e^((1−t)v) times the frozen-phase kernel above. At **every** v=2πij≠0 its residue is 2 for odd j and 1 for even j, independent of t: b=1 contributes 2, while b=1/2 contributes −1 exactly at even j, with e^(2πi(j/2){2t})=e^(2πijt). Thus the difference of any two shifted phase kernels is entire.

There is an elementary stronger conclusion in the original variable. Set ε=floor(2t) and use Parmenides's K_τ(s)=1/s−exp(τs)/(exp(s)−1). Within each open half interval, differentiating the shifted kernel with respect to t gives exactly

    ∂_t H_t(v) = [exp((1−t)v)−exp(−tv)]/v − 2
                  + [exp(−εv/2)+exp((1−ε)v/2)]/2.

Indeed the first term comes from differentiating the −1/v² part of 2K′_t(v)−K′_{ {2t} }(v/2)/4 after shifting. The b=1 singular part simplifies to −2t+2e^v/(e^v−1); the b=1/2 double-pole part is independent of t on each half interval, while its single rational contribution differentiates to the two displayed exponentials. Taking the Laplace transform yields

    ∂_t F(h+t) = log((q+t)/(q+t−1)) − 2/q
                  + 1/[2(q+ε/2)] + 1/[2(q−(1−ε)/2)].

Consequently F(h+t)−F(h+t₀) has a convergent power series in z on |z|<1 for any phases in [0,1], by integrating this formula separately on each smooth half interval and using continuity at the cut. Near either root the phase dependence is jointly analytic in t and z; the formula starts at order z².

Fix t₀ in the same half interval as a limiting root. Write the formal root equation as baseline series F(h+t₀) plus the Taylor series of that jointly analytic phase difference. The baseline has zero convergence radius by the nearest noncancelled simple Borel poles (constant residues 2; the two pole contributions add in the even coefficients). If the formal root were convergent, substituting it into the analytic phase difference would make the baseline series convergent as well, a contradiction. Hence **both formal roots diverge**, even though every phase difference converges. This argument does not claim a factorial rate for the coefficients of the roots themselves.
