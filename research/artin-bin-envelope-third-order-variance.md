# The Artin mesh first improves on equal mass at third order

For positive nonincreasing C⁴ f on [0,X], let E_R be the minimum of Σ f(a_i)(a_{i+1}−a_i)² over R consecutive cells. This extends the [second-order endpoint result](https://github.com/eliottcassidy2000/math/blob/23f38db811bf164ac36e0d9c9561ab7d84cf4565/research/artin-bin-envelope-optimal-adaptive-grid-endpoint-constant.md), still for the scalar envelope only.

Write w(x)=∫₀ˣ√f, W=w(X), λ=W/R, x=x(w), and b=x''/x'. Put B=∫₀ᵂ b and μ=B/W. Then
```
E_R = Wλ + λ² B
      + λ³ [ (7/12)∫ b² − (b(W)−b(0))/6 − ∫(b−μ)² ]
      + O(λ⁴).
```
Equal-√f-mass cells have the same expansion but without the term −λ³∫(b−μ)². Thus the first genuine improvement is precisely the variance of the log-Jacobian slope in mass coordinates. A mesh achieving it uses w-lengths λ−λ²(b(iλ)−`mean_i b(iλ)`) at indices i=0,…,R−1. This changes each cell by order R⁻², not order R⁻¹.

## Proof

A cell starting at w_i with w-length l_i has cost
```
l_i² + b(w_i)l_i³ + (7b(w_i)²/12 + b'(w_i)/3)l_i⁴ + O(l_i⁵).
```
Indeed its cost is the square of (x(w_i+l_i)−x(w_i))/x'(w_i); also x'''/x'=b'+b². Set D=7b²/12−b'/6. Using the integral of b instead of its left endpoint gives the equivalent cell expression
`l_i² + l_i² ∫cell b + l_i³ ∫cell D + O(l_i⁵)`.

For an optimum, the earlier endpoint bound yields l_i=O(λ) and V=Σ(l_i−λ)²=O(λ³). These follow also by bounding the cost below by Σl_i² and then comparing the cubic correction to equal mass and completing the square. With δ_i=l_i−λ, Cauchy gives Σ|δ_i|=O(λ), hence |w_i−iλ|=O(λ). Substitute the integral cell expression:
```
E = Wλ + V + λ² B + 2λ² Σ b(iλ)δ_i + λ³∫D + O(λ⁴).
```
For the cubic term, use ∫cell b=λ b(iλ)+O(|δ_i|+λ²); the remainder is O(λV+λ⁴). For the quartic term, |l_i³−λ³|=O(λ²|δ_i|), so its total error is O(λ⁴). The fifth-order remainders sum to O(λ⁴) as well.

Since Σδ_i=0, complete the square with b(iλ) centered at its discrete mean. The correction is at least −λ⁴Σ(b(iλ)−mean)², and the proposed lengths, which are positive for large R and sum to W, attain this lower bound in the expansion. The centered Riemann sum equals λ⁻¹∫(b−μ)²+O(1). The equal-mass comparison sets δ_i=0.

The cost of moving the grid is strictly positive at this order except when b is constant. That exception is not exponential f in x: solving b constant yields √f proportional to 1/(linear x), with the constant-density case included. In fact equal mass is exactly optimal in the exception: in w-coordinates the cost is a function of l alone, ((exp(b l)−1)/b)², strictly convex for b≥0, with the limit l² at b=0. Nonincreasing f ensures b≥0. The distinction fits the [coherence-versus-cost card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): an endpoint charge is shared by all near-optimal meshes, while its spatial variation governs the first useful redistribution. This does not remove the common-grid hypotheses in the arithmetic source.
