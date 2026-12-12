# Selberg's spectral edge: an exact finite heat-trace blind spot

## Result in the positive spectral-measure model

Fix a<b<X and d≥0. Compare an arbitrary probability law ν on [a,b] with
μ=(1−ε)σ+εδ_X, where σ is another probability law on [a,b] and 0<ε≤1.
There exist choices with equal moments of every degree 0 through d **if and only if**
$$
 \epsilon\leq \frac{2}{1+T_d\!\left(\frac{2X-a-b}{b-a}\right)}.
$$
Here T_d is the usual Chebyshev polynomial with T_d(cos θ)=cos(dθ).
This is an exact worst-case distinction threshold, not a claim about which measures arise from modular forms.

**Necessity.** Write C(x)=T_d((2x−a−b)/(b−a)). On [a,b] its absolute value is at most one. Matching its integral gives ε C(X)=∫C dν−(1−ε)∫C dσ≤2−ε.

**Sufficiency.** For d≥1 interpolate at the d+1 Chebyshev extrema t_0<...<t_d in [a,b]. If ℓ_j are the cardinal polynomials then sign ℓ_j(X)=(−1)^{d−j}=C(t_j). Therefore the signed atomic measure η=Σ_j ℓ_j(X)δ_{t_j} represents evaluation at X on the degree-d polynomial space, has mass 1, and has total variation Σ_j |ℓ_j(X)|=C(X). For d=0 take any one atom on [a,b]. The positive and negative masses of εη are ε(C(X)+1)/2 and ε(C(X)−1)/2. Add the same nonnegative filler of mass 1−ε(C(X)+1)/2 to either part. This normalizes them as ν and (1−ε)σ and gives all the desired moments. At equality the filler is zero. If ε=1, only d=0 is possible and the unused σ can be chosen arbitrarily.

The minimum separating degree is the smallest d for which
cosh(d arcosh((2X−a−b)/(b−a))) > 2/ε−1.
Near b its scale for a small atom is proportional to
sqrt((b−a)/(X−b)) log(1/ε), not merely log(1/ε). This estimate concerns exact real observations.

## Translation to a cuspidal heat bank

On the cuspidal space at one congruence level, fix τ>0 and put
x=e^{−τ(λ−1/4)}. Normalize the nonnegative weights e^{−τλ}, including multiplicities, by the heat trace H(τ). For the resulting law
$$
 m_k=e^{k\tau/4}\,\frac{H((k+1)\tau)}{H(\tau)}.
$$
A tempered eigenvalue gives x≤1; a complementary-series eigenvalue gives X>1. An isolated complementary atom of this normalized mass can therefore be hidden in the first d+1 heat values by a formal positive spectrum whenever the displayed threshold permits it. In this interpretation take a=0 for the full allowed tempered support in closure. The endpoint x=0 is not a genuine finite spectral value; strict blind spots persist with arbitrary sufficiently small positive a by continuity.

The ambiguity can hold even for exact raw heat samples and integer multiplicities. Fix rational 0<a<1<X and rational ε strictly below the threshold. Perturb the interpolation nodes to distinct positive rationals while preserving the strict total-variation budget, combine their rational signed weights with rational filler, and use a common integer multiple of all denominators of probability weight divided by x. This realizes both normalized laws with integer multiplicities, with the same H(τ), hence the same first d+1 raw samples. For arbitrary finite d the bound tends to one as X approaches 1, so small nonzero exceptional mass and arbitrarily small positive deficit remain possible with these constraints. Choose X close enough to 1 to respect any independently known lower bound below 1/4. These are finite candidate spectra, not a construction of two congruence levels. If desired the same unbounded tempered tail can be appended on both sides, preserving raw equalities.

**Exact example.** Take a=1/2, b=1, X=9/8 and d=2. Then the affinely rescaled outside point is 3/2, T₂(3/2)=7/2, and the limiting mass is ε=4/9. The tempered law is (1/6)δ_(1/2)+(5/6)δ_1. The other law is (5/9)δ_(3/4)+(4/9)δ_(9/8). Their degree-one and degree-two moments are respectively 11/12 and 7/8. Multiplicities (54,135) at (1/2,1) versus (120,64) at (3/4,9/8) give the same raw heat values at τ,2τ,3τ (the normalized H(τ)e^{τ/4} is 162). At τ=10 the exceptional λ=1/4−log(9/8)/10 also respects the Kim–Sarnak bound: log(9/8)<(1/8)−(1/8)^2/2+(1/8)^3/3<490/4096.

## What would go beyond the model

[Kim–Sarnak, Appendix 2 of Kim's symmetric fourth paper](https://doi.org/10.1090/S0894-0347-02-00410-1) bounds the complementary parameter by using a functorial lift and bounds on the resulting automorphic data, not by testing finitely many unsigned heat moments against arbitrary positive spectra. The archive's [finite-place GL_n Toeplitz inertia](https://github.com/eliottcassidy2000/math/blob/3e0f2b6bdf934446cd52fc4a01cccd79f16d0d84/05-knowledge/results/ramanujan_gl_n_spherical_toeplitz_inertia_trace_budget_20261212.md) differs because its Satake packet has *known finite rank*. The [decimal moment archive](https://github.com/eliottcassidy2000/math/blob/fd5a9554bc4be67033cbffbdea3752d8159ab7a6/05-knowledge/results/decimal_clock_proof_portfolio_20261209.md#3-exact-moment-limits-for-decimal-bags) differs because the coefficient grid and counts are fixed in advance. The transferable object is optimal bounded-polynomial separation.

A trace formula still needs to remove the continuous and residual terms to access the cusp-only H used here. To obtain a Selberg result, one needs arithmetic constraints ruling out the interpolation aliases on actual spectra, or a way to force positivity of all suitably localized tests using the geometric and Hecke data. Neither follows from the finite heat moments. This is a precise barrier/next-test for the [Selberg research problem](https://github.com/KStarGamer/prompts-for-problems-i-like/blob/main/selberg-eigenvalue-conjecture.md), not a solution.
