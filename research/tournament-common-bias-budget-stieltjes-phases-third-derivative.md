# Each linear-budget shoulder has an exact pole expansion

The [concurrent second-variation theorem](./tournament-common-bias-budget-exact-second-variation.md) fixes the curvature sign. At linear cost one can go further without differentiating individual eigenvectors: the **budget as a function of the gap** is a positive finite sum of simple poles on each active phase. The inverse gap curve need not have positive third derivative. A three-bond example shows its third derivative changing sign inside a single phase.

## Keep the active set, then eliminate the speeds

On a fixed analytic phase with at least one free bond, rescale the positive ground vector so the free speed is x_j/√c_j. Let b_j=√c_j on free bonds and zero elsewhere. Let R be the diagonal matrix of reciprocal fixed speeds on saturated bonds, and zero on free bonds. The clipped ground equation and the cost take the form
```
(A−λ R)x=λ b,
B−B_sat = bᵀx = λ bᵀ(A−λR)^(-1)b.
```
Here A−λR is positive definite: start from the positive-semidefinite ground-state matrix with all inverse speeds, then add its strictly positive free diagonal to the one-dimensional positive null direction. Put K=A^(-1/2) R A^(-1/2), z=A^(-1/2)b. In an orthonormal eigenbasis of K, with eigenvalues ρ_a≥0 and squared z-components w_a≥0, the formula becomes
```
B−B_sat = f(λ) = Σ_a w_a λ/(1−ρ_a λ).
```
All denominators are positive on the phase. This is an exact rational formula in λ, even when the original eigenvalue as a function of the budget is algebraic and lacks a simple formula. The pole weights depend on which bonds are pinned, not solely their number.

For n≥1 the derivatives are
```
f^(n)(λ) = n! Σ_a w_a ρ_a^(n−1)/(1−ρ_a λ)^(n+1)
```
with the zero mode understood directly for n=1. If any bond is pinned, some positive pole has positive weight: zᵀKz=(A⁻¹ b)ᵀR(A⁻¹ b)>0 by positivity of the Green kernel. Thus all inverse-budget derivatives are positive on that shoulder. For the gap λ(B) itself the signs need not alternate beyond curvature. Define a probability on the modes by weights proportional to w_a/(1−ρ_a λ)² and put t_a=ρ_a/(1−ρ_a λ). Then
```
d³λ/dB³ = 6(2(E t)²−E[t²]) / f'(λ)³.
```
This follows by differentiating the inverse function: (3f''²−f'f''')/f'^5. The sign is a true ratio-variance condition, not another positivity consequence of f''>0.

## Three bonds with a third-derivative sign flip

Take the unbiased clock with three bonds, unit costs, floor 1 on the first bond and floors 1/100 on the other two; all caps are 2. In the phase with only the first floor active,
```
A = tridiag(−1,2,−1),  b=(0,1,1),  R=diag(1,0,0).
B = 1 + λ[2 + (3/4)/(1−3λ/4)].
```
For example A⁻¹ b=(3/4,3/2,5/4), while the unique positive pole has ρ=3/4 and weight 3/4. The remaining weight is 2. At λ=1/10 and λ=3/5 the first rescaled height is (3λ/4)/(1−3λ/4)<1, while both free speeds from x=λ(A−λR)^(-1)b lie strictly between 1/100 and 2. By monotonicity of the obstacle solution these same conditions hold between these two gap values. Thus both points belong to the same phase.

The positive pole's derivative weight fraction is θ=(3/4)/(2(1−3λ/4)²+3/4). The third derivative has sign 2θ−1. It is negative at λ=1/10, positive at λ=3/5, and changes sign exactly once between them, at λ=(4/3)(1−√(3/8)). This doesn't contradict negative second derivative anywhere on the phase. It rules out expecting a completely alternating gap expansion just because the inverse budget has only positive pole terms, and supplies an exact scalar reconstruction on one whole active-set phase.
