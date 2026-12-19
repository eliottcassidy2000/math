# Tied interpolation triples select the largest pole penalty

The [fixed-midpoint active-triple theorem](https://github.com/eliottcassidy2000/math/blob/f91eda2711ae6819abcbc2e3828770907bb9b2cd/research/cauchy-rule126-nonlinear-exact-active-triple.md) need not assume the cheapest linear triple is unique or that all other reads have strict margins. For a fixed finite set of distinct positive shifted depths, retain all triples with minimum linear cost A. Among those tied triples choose one with **largest** unshifted cost J. Its quartic gives the exact small-noise optimum. If several have the same A and J, their quartics agree and give the same pair of laws.

This concerns the local independent-error model for fractional-linear profiles, not the realized Rule 126 errors.

## Why the maximization over tied J is necessary

Fix the midpoint parameters b₀,d₀, with d₀≠0. Write t_i=k_i+b₀>0 and β for half the difference of pole parameters. The half-difference of laws is P(t)/(t²−β²) with leading coefficient ω and constant coefficient −d₀β−ωβ². The symmetric bands are |P(t_i)|≤μe_i(t_i²−β²) in the common positive-denominator domain.

First temporarily ignore the constraint on P(0) and hold β fixed. By the [dual triple formula](https://github.com/eliottcassidy2000/math/blob/70872446d564dcce500d27fd0cb4dfcd59f2093f/research/rule126-optimal-one-spare-read-all-outliers.md), the maximum possible leading coefficient is

    μ min_T (A_T − β² J_T),
    A_T=Σ_{i∈T}|λ_i|e_i t_i²,    J_T=Σ_{i∈T}|λ_i|e_i.

Here λ denotes the leading-coefficient Lagrange weights on the triple. For every sufficiently small nonzero β, this minimum is attained precisely by the A-minimizers with largest J, because the other linear costs are strictly separated on a finite set. A maximizing polynomial exists by compactness, and equality in the dual bound forces the three signed observations on any minimizing triple. Thus the unique interpolant on that triple satisfies **all** bands, including any formerly tied reads. This statement also holds at β=0.

For the selected triple take its constant-coefficient weights κ and set c=Σκ_i sign(λ_i)e_i t_i² and C=Σκ_i sign(λ_i)e_i. Impose the numerator constraint at zero by the unique small root of

    d₀β + μc + μ(A−C)β² − μJβ⁴ = 0.

The construction is now feasible without assuming a strict margin to another read. Any competitor as good has β=O(μ) by the bound of this same triple. Its nonnegative signed slacks u_i give S=Σ|λ_i|u_i and leading coefficient μ(A−Jβ²)−S. The quartic residual is Σκ_i sign(λ_i)u_i + Sβ², so the nonzero derivative d₀ bounds the distance from the small root by O(S). The largest pole gain is then O(μ² S), too small to offset S. This proves exact optimality. When A and J both tie, all tied interpolants agree at every sufficiently small β by equality in the dual bound; in particular their c and C coincide. For positive shifted depths κ_i/λ_i is the positive product of the other two depths, so c>0: the optional zero-cubic-loss degeneracy of the algebraic theorem cannot happen in this positive-depth model.

## Explicit example

At t=1,2,3,4 use e_i=|P₀(t_i)|/t_i² with P₀(t)=(t−5/2)(t−7/2). The triples {1,3,4} and {2,3,4} both have A=1; their J are respectively 377/576 and 167/1152. The other A are 11/4 and 7/4. Any nonzero sufficiently small pole shift selects {1,3,4}; the other triple's smaller J would understate the cubic loss. If d₀=1 then c=P₀(0)=35/4 and the cubic coefficient is −(377/576)(35/4)². Both ties and their order follow from the rational observation weights, without simulating the automaton.
