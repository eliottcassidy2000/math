# The strong-wall defect law has a universal c+1 shift

In the [proportional-wall strong-end hierarchy](https://github.com/eliottcassidy2000/math/blob/9304230127fe83a89b45e8d89eefc83e943181d3/research/hadamard-staircase-hankel-strong-end-full-defect-hierarchy.md), the centered side count Z_c at any fixed nonzero defect d has the sharper law

    Pr(Z_c=±d) = [4(c+1)]^(−2d²)
                 [1 + (d²/2−1/8)c^−2 + o_d(c^−2)]   (d≥1),

where the left side means either sign separately. In particular the first correction is the same additive shift c→c+1 in every defect sector. The second correction sees one additional eigenvalue even though the leading probability uses only the first d. The limits remain ordered: radius, number of probes in the proportional regime, then c→∞ at fixed d.

## Expanding the Cauchy exterior integral

Write E_d for the elementary symmetric eigenvalue sum in the source theorem. After removing its known leading asymptotic, it is the expectation of

    ∏_i sqrt[(c+u_i)/(c+1+u_i)] · ∏_(i,j) [1+(u_i+u_j)/c]^−1

under the d-point Jacobi ensemble on [0,1] with weight sqrt((1−u)/u). Put S_j=Σu_i^j. The log of the displayed factor is a/c+b/c²+O_d(c^−3) uniformly, where

    a = −d/2−2d S_1,
    b = d S_2+S_1²+S_1/2+d/4.

The half-integer sine orthogonal polynomials in the hierarchy proof give the multiplication-by-u Jacobi matrix with diagonal 1/4,1/2,1/2,… and off-diagonals 1/4. Indeed multiplication by cos θ is the average of the two adjacent half-integer sine modes, except the missing lower mode at the first position is minus the first mode. Since u=(1+cos θ)/2, the claimed entries follow. For the rank-d projection ensemble, the mean of a linear statistic f is tr(P f P), and its variance is tr(P f (I−P) f P); these identities follow from the one- and two-point determinants. Reading the Jacobi matrix gives

    E S_1 = d/2−1/4,   Var S_1=1/16,   E S_2=3d/8−1/4.

Thus E a=−d², E b=5d²/8, and Var a=d²/4. Expanding the exponential yields

    E_d / E_d,leading =
      1 − d²/c + (d⁴/2+3d²/4)/c² + O_d(c^−3).

## Remove the next eigenvalue before squaring

Let A_d be the product of the d largest eigenvalues κ_j. The only relative order c^−2 term of E_d other than A_d replaces κ_d by κ_(d+1). By the leading eigenvalue law its relative size is (1/16)c^−2+o_d(c^−2). Replacing an earlier eigenvalue costs at least c^−4; collectively the terms using any index above d+1 are O_d(c^−4) relative, by the trace tail after d+1 from the source proof. Therefore the coefficient of c^−2 in A_d/A_d,leading is d⁴/2+3d²/4−1/16.

The signed defect probability is (A_d/2^d)² up to relative O_d(c^−4). For exactly d nonzero summands every alternative selection pays at least c^−4 in the squared eigenvalues. The chance of extra nonzero summands outside the leading d is O_d(c^(−4d−2)) in that contribution. More globally, the sum of weights of configurations with at least d+1 nonzero summands is bounded by the (d+1)-st elementary symmetric sum of the squared eigenvalues times 2^(-(d+1)), also O_d(c^(−4d−2)) relative. Squaring the A_d expansion gives the coefficient 2d⁴+3d²/2−1/8 in the unshifted probability bracket. Moving the linear term into (c+1)^(−2d²) leaves d²/2−1/8. This is a correction inside the limiting Hankel model, not a uniform finite-wall asymptotic or a prime-spacing law.
