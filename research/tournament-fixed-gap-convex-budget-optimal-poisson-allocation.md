# Convex speed budgets lead to a contractive nonlinear Poisson allocator

Extend [Euler's linear common-bias allocation](./tournament-fixed-gap-common-bias-optimal-bond-budget.md) to an arbitrary weighted power budget Σ c_j s_j^p = B, with p≥1, c_j>0, B>0. On a compressed path let the bond rates be s_j r,s_j ℓ, with r,ℓ>0 fixed. The [common-bias height theorem](https://github.com/eliottcassidy2000/math/blob/9001bd2e83fbc6db7929d285de2225019a7f23bd/research/tournament-fixed-gap-common-bias-exact-height-closure-classification.md) reduces the spectral gap to the bottom eigenvalue of diag(s) A, where A has diagonal r+ℓ and symmetric neighboring entries −√(rℓ).

Put β=1/(p+1), α=2p/(p+1), and θ=(p−1)/(p+1). The vector equation
```
 A x = c^β x^θ
```
uses componentwise powers and has a unique positive solution. Define Q=Σ c_j^β x_j^α. Then the unique fastest allocation and its exact rate are
```
 s_j = (B/Q)^(1/p) (x_j²/c_j)^β,
 λ_max = (B/Q)^(1/p).
```
No limit in path length or particle count is taken. This is a local fixed-budget result; legal moves and the stationary law at common bias are unchanged.

## A globally convergent solver

The positive Green kernel A⁻¹ sends positive vectors to positive vectors. The map x↦A⁻¹(c^β x^θ) is a contraction of ratio θ in the log sup metric d(x,y)=max_j |log(x_j/y_j)|: apply the componentwise inequalities e^(−d)y≤x≤e^d y, raise to θ, then apply the positive linear kernel. The positive orthant in these coordinates is complete. Thus arbitrary positive initialization converges to the unique x, with an explicit geometric error bound. The ratio is sharp because a global rescaling of x is raised exactly to θ. At p=1, θ=0, so one ordinary Poisson solve gives x=A⁻¹√c. For uniform cost c=1 this is the original profile; weighted linear prices allocate s_j proportional to x_j/√c_j.

## Why this is optimal, not just a critical point

For any feasible s insert the Poisson solution into the Rayleigh quotient. Its numerator is xᵀAx=Q. Hölder gives
```
 Q = Σ (x_j²/s_j)^(p/(p+1)) (c_j s_j^p)^(1/(p+1)),
 Σ x_j²/s_j ≥ Q^((p+1)/p) B^(−1/p).
```
This gives the rate upper bound above. The proposed allocation realizes equality and satisfies diag(s)A x=(B/Q)^(1/p)x. A strictly positive eigenvector of this irreducible tridiagonal ground-state problem identifies its lowest eigenvalue. Equality in Hölder pins every speed ratio, so the maximizer is unique. The left eigenvector in symmetric coordinates is x/s, proportional to Ax, and the usual diagonal gauge converts it to the one-height transport prices.

For the unit-cost max-speed budget s_j≤S, saturation s_j=S is uniquely optimal since the Rayleigh probe is positive at every coordinate. The optimizer under (Σ s_j^p)^(1/p)=S approaches this flat allocation as p→∞: the feasible equal-speed lower bound S(m−1)^(−1/p) and the coordinatewise upper bound S squeeze the optimal rate, and any nonflat limiting allocation would give a strict Rayleigh loss. This separates the linear-cost parabola from the flat hard-cap budget.
