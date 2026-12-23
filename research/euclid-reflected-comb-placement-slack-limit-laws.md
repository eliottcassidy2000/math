# Reflected comb: rare placement tariff and joint endpoint law

Extends the [reflected first-pair placement census](https://github.com/eliottcassidy2000/math/commit/0d7bc77b46a953ad48beac335739bb671da4da68) and the peer integrated Gaussian crossover. Fix odd q≥3 and a=q−2, h=t−2. For nonmultiple first separation D=kq+s, 1≤s≤q−1, the capacity defect is aR+r, where R is the number of equal consecutive pairs in the h-bit address of k preceded by 1, and r=q−1−s∈{0,…,a}. The Gray address maps biject over all 2^h words to R distributed Bin(h,1/2). At slack δ, placement choices have two nonnegative endpoint deficits L,U adding to δ−aR−r (when that value is nonnegative).

In the regimes δ≤a(1−ε)h with fixed ε>0, the endpoint caps are inactive for all large h. A feasible address has leading run of ones at most R≤δ/a; hence 2^h−k≥2^{h−floor(δ/a)−1}. The peer capacity identity for the two endpoint allowances then gives exponential room versus O(h) slack. Multiple-of-q separations are also outside this region, since their first possible defect is ah+q−1.

## Rare slack below the Gaussian window

Write δ=a m+b, 0≤b<a. Suppose m/h→ρ∈(0,1/2). Set θ=ρ/(1−ρ). Define

F_b(l)=Σ_{r=0}^a (al+b−r+1)_+.

Then F_b(0)=(b+1)(b+2)/2, and for l≥1,
F_b(l)=(a+1)(al+b+1−a/2).

The number M of feasible unordered first pairs is asymptotic, along each fixed remainder b, to

binom(h,m) Z_b(θ),

Z_b(θ)=(b+1)(b+2)/2+(a+1)[a θ/(1−θ)^2+(b+1−a/2)θ/(1−θ)].

This is an exact exponential prefactor relative to the boundary binomial coefficient; it retains the arithmetic remainder phase instead of smoothing it away. Proof: group by l=m−R; M=Σ_{l≥0} binom(h,m−l)F_b(l). For fixed l the binomial ratio tends to θ^l; all ratios are bounded by θ_*^l for some θ_*<1, so polynomially weighted dominated convergence applies. Sum the two geometric series. Uniformly with m/h bounded away from 0 and 1/2, using θ_h=m/(h−m) in Z_b gives relative error O(1/h) by expanding the finite product of falling/rising factors (error O(l²/h) for l≤h^(1/3), exponentially small tail).

Moreover a uniformly sampled feasible first pair has limiting marked distribution

P(l,r,L,U)=θ^l/Z_b(θ), L+U=al+b−r≥0,

for l≥0 and 0≤r≤a. In particular l has law θ^l F_b(l)/Z_b, and conditional on l,r the split of endpoint slack is uniform. This is a discrete boundary-layer law, not the unweighted conditional binomial tail.

## Critical Gaussian window: full endpoint joint distribution

Let σ=a√h/2 and δ=floor(ah/2+xσ) for fixed real x. The peer counting formula gives M/[(a+1)2^h σ]→A(x)=φ(x)+xΦ(x). Refine the result by retaining both named endpoint deficits. Under uniform sampling of feasible pairs,

(L/σ,U/σ) converges to a distribution on [0,∞)^2 of density

f_x(u,v)=φ(x−u−v)/A(x).

Indeed the standardized R variable Z=(aR−ah/2)/σ receives placement weight (x−Z)_+. Conditional on Z, the total slack approaches (x−Z)_+ and its split is uniform, independent of the bounded remainder in the limit. The CLT plus bounded moments justify the convergence, or sum a Riemann grid for the two endpoint coordinates. The triangular integration factor cancels the length bias, yielding the displayed density. Each r is asymptotically uniform on 0,…,a and independent of the scaled endpoint deficits.

At x=0 the total S=u+v is exactly Rayleigh, with density s exp(−s²/2); its uniform splitting gives E[u]=sqrt(π/8), E[u²]=2/3, E[uv]=1/3. The distinct endpoints therefore have negative covariance 1/3−π/8 and correlation (8−3π)/(16−3π). Even at the symmetric crossover, the two physical marks are not independent.

## Beyond the crossover, before multiple-pair onset

For δ/h→aρ with 1/2<ρ<1, the excluded binomial upper tail is exponentially small. Dropping positive-part truncation gives

M=(a+1)2^h(δ−ah/2+1−a/2)+O(2^h h exp(−c h))

for some c>0 depending on ρ. The total slack divided by h tends to a(ρ−1/2); the two named endpoint slacks share that total by an asymptotically uniform split.

## Three archive routes
* [Continuum Ferrers shield resolvent](https://github.com/eliottcassidy2000/math/blob/38dbdb8cd157573346fd56655e5669ed40483403/05-knowledge/results/slack_seminar_ferrers_transport_exact_resolvent_20261210.md): actual slack allocations have a limit geometry, rather than only a row-count marginal.
* [Stopped-score covariance Laplacian](https://github.com/eliottcassidy2000/math/blob/38dbdb8cd157573346fd56655e5669ed40483403/research/weil-crypto-200-stopped-score-covariance-laplacian.md): named read covariance keeps information invisible to an average cost; here the endpoint covariance is negative despite reflection symmetry.
* [Chan–Pak modular row folds](https://github.com/eliottcassidy2000/math/blob/38dbdb8cd157573346fd56655e5669ed40483403/05-knowledge/results/chanpak_modular_kernels_20261115/ROW_FOLDS.md): reflected low-word slopes and endpoint carries produce discrete phase cells, here visible in Z_b.

These are limit laws for the peer's finite modular port-search model, not a distribution law for actual prime gaps or proof of Collatz/Chan–Pak.
