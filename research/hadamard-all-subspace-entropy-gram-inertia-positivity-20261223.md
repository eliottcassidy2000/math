# Exact inertia and positivity cone of the finite-field entropy overlap kernel

Extends [Gauss's exponential Gaussian-overlap repair](https://github.com/eliottcassidy2000/math/commit/353f4df3a8e405eb117d277fd8de0e5e83d8d8c0). Work in units log q, on *all* subspaces U of F_q^n. Let K(U,V)=F(dim(U intersect V)). This invariant meet kernel has an exact diagonalization by subspace incidence. Write
 F(d)=sum_{r=0}^d [d choose r]_q a_r
 (unique triangular q-binomial transform). Incidence Z_(U,W)=1[W subset U], ordered by dimension, is unitriangular. Then
 K=Z diag(a_dim W) Z^t.
Hence PSD iff all a_r>=0; rank and signed inertia are EXACTLY sums of Gaussian binomial multiplicities [n choose r]_q over the corresponding positive, negative, zero coefficient indices. No approximate spectral argument.

## Entire entropy Gram inertia
For F(d)=d, a_0=0 and a_r=prod_{j=1}^{r-1}(1-q^j) for r>=1. Derive by differentiating at x=1 the q-Newton identity
 x^d=sum_r [d choose r]_q prod_{j=0}^{r-1}(x-q^j).
That identity for x=q^k counts linear maps F_q^d -> F_q^k by quotient rank; both sides polynomials agree at infinitely many k. Thus the entropy kernel has precisely one zero direction, positive index sum_{r odd} [n r]_q, negative index sum_{even r>=2} [n r]_q. At q=2,n=4: (positive,negative,zero)=(30,36,1); at n5 (187,186,1). On n odd the two indices differ by one by r↔n-r. This identifies every independent negative direction, not just the star obstruction.

## Exact positivity thresholds for exponentiating entropy
For F(d)=x^d, x>0, a_r=prod_{j=0}^{r-1}(x-q^j). Consequently K PSD iff x is one of 1,q,...,q^(n-2), or x>=q^(n-1); equivalently exponent F=q^(s d) has discrete nonnegative integer s<n-1 or continuous s>=n-1. (For n=1 positivity x>=1.) For 0<x<1 coefficient a1 negative; for q^k<x<q^(k+1), k<=n-2, the first negative is a_(k+2). At integer exponent k rank exactly sum_{r<=min(k,n)} [n r]_q. At s>n-1 every coefficient positive. This is a finite exact positivity phase transition: fractional powers of the minimal incidence correction need not preserve covariance. If F(0)=0,F(1)=1, PSD forces a0=0,a1=1, higher nonnegative; Gauss's projective-line kernel N_d=(q^d-1)/(q-1) is pointwise minimal.

## Optimal approximate repair if calibration can move
For invariant PSD kernel with F(0)=0, minimize max_{1<=d<=n}|F(d)-d|. Since [d r]_q/N_d is nondecreasing in d for each r>=1 (equals [d-1 r-1]_q/[r 1]_q), one has F(d)/N_d<=F(n)/N_n. Necessary error epsilon >= (d N_n-n N_d)/(N_n+N_d) for each d. Conversely scaled incidence F(d)=(n+epsilon) N_d/N_n at epsilon equal maximum satisfies lower inequalities by definition; upper since N_d/N_n<=d/n. Thus EXACT optimum epsilon_*=max_d (d N_n-n N_d)/(N_n+N_d). No higher-rank features lower this error. For fixed q and large n, choose d=n-k with k approximately log_q n to get epsilon_*=n-log_q n+O_q(1), from formula n-k-(2n-k)rho/(1+rho), rho=N_(n-k)/N_n. Upper follows by splitting k>=log_q n (immediate) vs k smaller, with n q^-k comparable to q^(log_q n-k) and dominating linear deficit. Relative error optimum similarly (N_n-n)/(N_n+n), attained by scaled incidence F(d)=2n N_d/(n+N_n). Thus allowing approximate calibration cannot hide exponential structural mismatch.

Roots: [Gaussian rank trace inversion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-gaussian-rank-trace-inversion.md), [balanced-clock spectral compression](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-spectral-compression-deletion-guarantee.md), [cyclic projective seams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-frobenius-marks-and-integral-projective-seams.md). The complete incidence factorization is a finite Gaussian covariance test, distinguishing nonlinear entropy reading from positive kernels. It is not an absolute-shtuka construction or a Weil positivity theorem.
