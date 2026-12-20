# The binomial-clock part of the smooth staircase field is an explicit rank-one term

The [macroscopic smooth Gaussian theorem](https://github.com/eliottcassidy2000/math/blob/bdce81f69b3ac9129e5ac6ee0d043c4eefc2034c/research/gilbreath-staircase-macroscopic-smooth-gaussian-spin-transfer.md) separates the binomial clock from the fixed-rank residual on polynomial tests. For every smooth compact-bulk profile f, the actual linear clock direction is explicit. Let D be the binomial rank, T_m=(D−N/2)/m with N=m(m+1)/2, and S_m(f)=sum_i f(i/m)(X_i−1/2). Then

    (S_m(f_1),...,S_m(f_k),T_m) -> (G(f_1),...,G(f_k),T)
    Var(T)=1/8,
    Cov(G(f),T)=1/(2π) ∫_0^1 f(x)x/sqrt(1−x²) dx.

The vector on the right is jointly Gaussian. In particular, with J_f equal to the displayed integral without its coefficient,

    G(f) = (4J_f/π) T + R(f),

where the entire residual vector is independent of T. The clock contributes exactly 2J_f J_g/π² to the limiting covariance. Reads with J_f=0 need no regression correction, including sign-changing reads orthogonal to this explicit density.

Proof. The odd-polynomial fixed-rank argument in the source applies simultaneously to a polynomial approximation of any linear combination of compact-bulk profiles and the additional profile x, which is itself an odd polynomial and gives T_m exactly. The source's Lipschitz variance bound and fourth-moment argument therefore apply without discarding the rank coordinate. Subsequence Gaussian limits are determined by the compact-bulk covariance, the exact binomial variance, and the remaining cross-covariance. For that cross-covariance, the raw clock exponential tilt and the [fair rank-one profile](https://github.com/eliottcassidy2000/math/blob/53d3c2e93bca15bee3f5e5aae5a6ad0a01ce1d96/research/gilbreath-cauchy-fair-clock-exact-profile-and-information.md) give the exact finite identity

    Cov(S_m(f),T_m) = (1/(2m)) ∑_(i≡m mod 2) f(i/m) w_i².

On the compact support w_i² converges uniformly to 2x/(π sqrt(1−x²)), by the central-binomial asymptotic. The marked parity grid has mesh 2/m. The Riemann sum gives the coefficient above, and proves uniqueness of the joint Gaussian limit. Orthogonal Gaussian projection gives the residual law. As a normalization check, the integral of x²/sqrt(1−x²) from zero to one is π/4; the clock's own profile then has coefficient one.

This identifies the rank fluctuation visible in the randomized experiment, not a proof that conditioning on the single most central rank preserves the residual smooth law, and not an assertion about prime adjacency.