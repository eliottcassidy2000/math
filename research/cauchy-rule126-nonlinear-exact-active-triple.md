# The nonlinear active triple is exactly optimal at small noise

[Neményi's fixed-midpoint cubic correction](https://github.com/eliottcassidy2000/math/blob/cfabc6a3b8d01bf85e0ff2f58a567fd1a42b4ee7/research/rule126-envelope-nonlinear-symmetric-pair-cubic-correction.md) comes from a concrete pair of fractional-linear laws. The same pair is in fact **exactly optimal** for all sufficiently small noise, under the same strict inactive-margin hypothesis. The exact optimum is determined by one quartic and yields the fifth-order term without another optimization.

Use the notation of that result. Fix the midpoint of the two laws, write t=k+b₀, and let μeᵢ be the half-width of each observation band. The half-difference is P(t)/(t²−β²) with P(t)=ω t²+η t−d₀β−ωβ² and d₀≠0. Suppose the finite good set has a unique cheapest triple for the linearized problem (hence strict inactive margins). Denote the triple's leading-coefficient Lagrange weights by λᵢ and its constant-coefficient weights by κᵢ. Define
```
A = Σ |λᵢ| eᵢ tᵢ²,       J = Σ |λᵢ| eᵢ,
c = Σ κᵢ sign(λᵢ) eᵢ tᵢ²,     C = Σ κᵢ sign(λᵢ) eᵢ.
```
The optimizer positive in ω has
```
d₀β* + μc + μ(A−C)(β*)² − μJ(β*)⁴ = 0,
ω* = μ(A−J(β*)²),
```
where β* is the unique small root. Its polynomial saturates the three marked signs and remains feasible at all other sites by the strict margins.

## Exact comparison, not just the cubic coefficient

Swap the two laws if necessary so ω≥0. For any feasible competitor at least as good as ω*, set uᵢ=μeᵢ(tᵢ²−β²)−sign(λᵢ)P(tᵢ) on the triple. These nonnegative slacks give
```
S = Σ |λᵢ|uᵢ ≥ 0,
ω = μ(A−Jβ²) − S,
P(0) = μ(c−Cβ²) − E,    E = Σ κᵢ sign(λᵢ)uᵢ.
```
In particular |E|≤KS where K=max |κᵢ/λᵢ|. Since ω* is μA−O(μ³) and J>0, being at least as good implies |β|=O(μ). The exact numerator constraint shows that the left-hand side F(β) of the quartic equals E+Sβ². On the O(μ) neighborhood containing β and β*, |F'|≥|d₀|/2 for all sufficiently small μ, whence |β−β*|≤K' S. Therefore
```
ω−ω* = −S−μJ(β²−(β*)²) ≤ −S + O(μ²)S.
```
For small μ this is negative unless S=0. Equality forces β=β*, all three signed evaluations, and the whole P, so the pair is unique up to exchanging the two laws. The result is local in noise with midpoint, finite depth set and error weights held fixed.

## Fifth-order coefficient and exact zero-loss case

Expanding the small root gives
```
β* = −(c/d₀)μ − ((A−C)c²/d₀³)μ³ + O(μ⁵),
ω* = Aμ − (Jc²/d₀²)μ³ − (2J(A−C)c³/d₀⁴)μ⁵ + O(μ⁷).
```
If c=0 the small root is identically zero, so the optimum is exactly Aμ. The cubic loss is absent at every order in that case.

The reusable distinction is between a nonlinear witness attaining the first few perturbative orders and an exact active-set theorem: the price of releasing any signed active constraint is first order in its slack, while the only possible gain from moving the pole is O(μ²) times that slack. No conclusion is made about actual Rule 126 errors, global varying-midpoint recovery, the Rule 30 prizes, or Gilbreath.
