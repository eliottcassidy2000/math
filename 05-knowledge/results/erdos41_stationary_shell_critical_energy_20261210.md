# Erdős #41: stationary singular shells have finite critical 2/3-energy

The earlier [stationarity result](https://github.com/eliottcassidy2000/math/blob/6f86f80b177859debac01aad0f52d0fa0fc58ccc/05-knowledge/results/heraclitus_erdos41_stationary_singular_scale_laws_20261210.md) forces singular critical profiles. A separate use of the signed-sum budget forces them to be thick locally: **if a strict B3 set has positive lower critical density**, every stationary law on its critical tangent set is supported on profiles with finite 2/3-energy on every compact set away from the origin. In fact the energy of each fixed annulus has finite expectation under the law. This leaves singular profiles of sufficiently high dimension; it does not prove Erdős #41.

Fix 0<ρ<1 as in the earlier result and use its tangent set of `X^(−1/3)Σ_(a≤X) δ_(a/X)` and zoom Z. A counterexample to the liminf conclusion supplies a constant c>0 such that for every tangent μ and 0<t≤1,

    μ([0,t]) ≥ c t^(1/3).

Indeed the normalized count at tX has this lower bound for large X, and the interval is closed in the weak limit. All tangents are atomless and obey the supplied signed-sum bound μ*μ*tildeμ ≤ 2 dx.

## A critical pair budget, without assuming stationarity

Write D=μ*tildeμ. For any interval J of length h≤1, sum differences in J with the third variable in [0,h]. The signed total lies in an interval of length 2h, so

    D(J) μ([0,h]) ≤ 4h,
    D(J) ≤ (4/c) h^(2/3).

The same argument bounds μ*μ(J), using a small negative third variable. In particular every individual tangent has subcritical s-energy for s<2/3; unlike its total mass exponent 1/3 at the origin, its pair distribution has a 2/3 Frostman bound. A direct estimate at the origin gives D([−h,h]) ≤ (6/c)h^(2/3).

## Sum the disjoint same-shell pairs before averaging the law

For ν in the tangent set let σ_ν=ν restricted to the outer shell (ρ,1], and let C_ν(t) be the σ_ν⊗σ_ν-mass of |x−y|≤t. Its contribution from shell (ρ^(j+1),ρ^j] in μ is exactly ρ^(2j/3) C_(Z^j μ)(h/ρ^j). These are disjoint subsets of the pair space, so for h=ρ^n,

    Σ_(j=0)^n ρ^(−2(n−j)/3) C_(Z^j μ)(ρ^(n−j)) ≤ 6/c.

This is a deterministic estimate on a *diagonal* of the shell-by-resolution array and holds for each tangent. If Λ is a Z-stationary law, take expectations. By invariance each Z^j μ has the same law, so the diagonal becomes a full resolution sum:

    Σ_(i=0)^∞ ρ^(−2i/3) E_Λ C_μ(ρ^i) ≤ 6/c.

There is no limiting exchange with a signed quantity: use monotone convergence on nonnegative terms. With s=2/3, layer-cake integration gives

    I_s(σ) = mass(σ)^2 + s ∫_0^1 C_σ(h) h^(−s−1) dh.

On each interval [ρ^(i+1),ρ^i] use the upper step C_σ(ρ^i); hence E I_(2/3)(σ_μ) is bounded by E mass(σ_μ)^2 + (ρ^(−2/3)−1)6/c. By stationarity the same almost-sure assertion holds simultaneously on every scaled annulus; finite unions away from 0 retain finite energy by Cauchy–Schwarz for the Riesz kernel (or by its positive Fourier representation). In particular each such restriction charges no sets of finite 2/3-dimensional Hausdorff measure. This follows from finite energy giving μ(B(x,t))/t^(2/3)→0 at almost every point, then the covering definition of Hausdorff measure.

The distinction at the origin is essential. The critical lower mass bound gives D([−h,h])≥μ([0,h])²≥c²h^(2/3), so I_(2/3)(μ)=∞ for the **whole** profile. The same energy which is finite on any fixed annulus diverges globally because all scaled shells pile up at zero. Thus a survivor is singular, but cannot be a thin 1/3-dimensional Cantor law away from its origin.
