# Optimal allocation of a common-bias atomic repair budget

The [common-bias clock](https://github.com/eliottcassidy2000/math/blob/9001bd2e83fbc6db7929d285de2225019a7f23bd/research/tournament-fixed-gap-common-bias-exact-height-closure-classification.md) has an exact, density-independent spectral gap. Fix r,l>0, and give bond j rates s_j r,s_j l on the m-site compressed path. Among positive speeds with fixed budget Σ_j s_j=S, the unique allocation maximizing the gap is

    s_j = S h_j / Σ_i h_i,

where h solves the discrete Dirichlet Poisson problem

    (r+l)h_j − sqrt(rl)(h_(j−1)+h_(j+1)) = 1,
    h_0=h_m=0.

The maximum gap is exactly S/Σh_j. Its increasing context-price weights are also obtained explicitly: in the symmetric coordinates the adjoint eigenvector is constant, so the weights in the untransformed height coordinates reduce to the positive diagonal gauge times 1.

## Proof

Let A be the symmetric (m−1)-square matrix with diagonal r+l and neighboring entries −sqrt(rl). It is positive definite, and the inverse sends the positive constant vector to a positive vector (alternatively use the positive Green kernel or the formulas below). The one-height generator's negative is diagonally similar to diag(s_j) A: use a geometric gauge to balance r and l. Its lowest eigenvalue has the Rayleigh formula

    λ(s) = min_(u≠0) uᵀ A u / Σ_j u_j²/s_j.

Insert h=A^(-1)1. The numerator is Σh_j, and Cauchy–Schwarz gives Σ h_j²/s_j ≥ (Σh_j)²/S. Thus λ(s)≤S/Σh_j, with equality possible only when s is proportional to h. For that allocation diag(s) A h=s=(S/Σh)h, a strictly positive eigenvector; the irreducible tridiagonal ground state is positive, so its eigenvalue is the lowest one. This proves attainment and uniqueness. In symmetric A coordinates the left eigenvector of diag(s)A can be taken as diag(s)^(-1)h, which at the optimum is constant. No switching of the directional bias or stationary law is involved.

## Explicit profiles

If r=l, then h_j=j(m−j)/(2r), hence

    λ_max=12rS/[m(m²−1)].

For unequal rates let a=sqrt(r/l), and write θ=log a (nonzero, of either sign). Then

    h_j = [1−cosh((j−m/2)θ)/cosh(mθ/2)]/(sqrt(r)−sqrt(l))².

Substitution verifies the recurrence and both boundary values. The profile increases toward the center and approaches a flat interior when the bias is large at fixed size. In the symmetric limit it recovers the parabola. For example with m=5 and r=l=1, S=4, optimal speeds are (4/5,6/5,6/5,4/5), giving gap 2/5 instead of 2−2cos(π/5).

This optimizes an imposed local clock budget. It does not change which atomic hops are legal, their path distances, or whether the other Steiner clocks support the same moves.
