# A clipped budget shoulder has pointwise negative curvature

The concurrent [strict-concavity criterion](./tournament-common-bias-budget-strict-concavity-criterion.md) and [analytic phase description](https://github.com/eliottcassidy2000/math/blob/9dc4a37c2ef3a29bd64acfb8cfd30e0e5b87d1da/research/tournament-common-bias-budget-affine-phase-and-analytic-shoulders.md) show where an affine interval can occur. A stronger statement holds on each open regular phase: the optimized gap has **strictly negative second derivative at every budget** if p>1 or if any positive bond speed is held at a floor or cap. There are no isolated zero-curvature points on those shoulders. For p=1 and no saturated bonds the solution is the Poisson ray, and the second derivative is identically zero.

## An exact curvature identity

Let C(s)=Σ c_j s_j^p, let s=s(B), and write the linear symmetric pencil
```
 M(s)=A^(1/2) diag(s) A^(1/2),   M' = A^(1/2) diag(s') A^(1/2).
```
Let u_0 be a unit ground vector for its simple smallest eigenvalue λ and let u_a,λ_a be the remaining orthonormal eigenpairs. On a fixed active set the optimal speeds and λ are analytic, and the free-coordinate stationarity relation is ∂_j λ=η ∂_j C, with η>0 the budget marginal. Saturated speeds have s'_j=s''_j=0. Differentiating C(s(B))=B twice and using the spectral second derivative for a simple eigenvalue gives
```
 Λ''(B)
   = −2 Σ_(a>0) |〈u_a,M' u_0〉|²/(λ_a−λ)
     − η p(p−1) Σ_j c_j s_j^(p−2) (s'_j)².
```
For the first term, differentiate the normalized eigenvector equation once: its component along u_a is −〈u_a,M'u_0〉/(λ_a−λ). The remaining second-order pencil term is 〈u_0,M''u_0〉=∇λ·s''=η∇C·s'', which is exactly the second term displayed by the twice-differentiated budget equality. These are two different sources of curvature: moving the ground state, and nonlinear consumption of budget.

If p>1, the second term is strictly negative because C'=1 requires s'≠0. When p=1 the first term vanishes only if M'u_0 is proportional to u_0. Put v=A^(-1/2)u_0, the strictly positive ground vector of diag(s)A. The two proportionality equations force s'_j/s_j to be constant across all bonds, since (Av)_j=λ v_j/s_j>0. A saturated positive coordinate has s'_j=0, so the constant would be zero and C'=1 would fail. Thus the first term is strictly negative on every linear-cost clipped shoulder. Conversely on the unbounded linear Poisson ray the normalized ground direction is unchanged and both terms vanish.

This identity applies within a smooth phase. At a fully saturated transition there may instead be a jump between the [two shadow prices](./tournament-common-bias-budget-shadow-price-and-corner-kink.md); one must not differentiate across that corner.
