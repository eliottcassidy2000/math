# Exact laws behind the higher silent-edit band extremes

The [fixed-band extreme representation](https://github.com/eliottcassidy2000/math/commit/911b3a60e66dc22d1bd4d8b97a55e867b4c872f6) says that an edge with r swaps reuses the top r points of a common Poisson process, rather than adding r independent Gumbels. That distinction gives an exact joint transform, covariance, and a new Gaussian limit in the number of swaps of the *limiting process*.

Let X_1>X_2>... be the descending points of intensity exp(-x)dx on R, and S_r=X_1+...+X_r. Under u=exp(-x), exp(-X_i)=T_i is the i-th arrival of a rate-one Poisson process. For fixed R, T_R~Gamma(R,1), and B_j=T_j/T_(j+1), j<R, are independent Beta(j,1), independent of T_R. This follows by transforming the arrival time density exp(-t_R) on 0<t_1<...<t_R, whose Jacobian contributes t_R^(R−1) product B_j^(j−1). Put E_j=−j log B_j, so E_j are independent mean-one exponential variables.

The **simultaneous** factorization is
```
S_r = −r log T_R + sum_(j<R) min(r,j) E_j/j,    1<=r<=R.
```
In particular S_r has distribution −r log Gamma(r,1) + Gamma(r−1,1) with independent terms (the second term is zero at r=1). For arbitrary nearby transform arguments z_1,...,z_R, the joint moment generating function is exactly
```
Gamma(R−sum_r r z_r) / Gamma(R)
    * product_(j<R) (1−sum_r min(r,j) z_r/j)^(-1).
```
The domain is precisely where every factor is finite as an expectation: R−sum r z_r>0 and each displayed product denominator is positive. This joint transform preserves the shared primitive points that independent Gumbel summation would erase.

For 1<=r<=u, with psi_1 the trigamma function and H_j harmonic numbers,
```
Cov(S_r,S_u)=ru psi_1(u)+(r−1)+r(H_(u−1)−H_(r−1)).
```
Proof: use R=u above and independence. In particular Var(S_r)=r² psi_1(r)+r−1. For the normalized tournament edge with r swaps and residual motif M, the law is S_r/2 plus an independent Gumbel Y_M/(2 sqrt(2)) when M is present. Thus the covariance of two bands on the same side is one quarter of the swap covariance, plus pi²/48 if they reuse the same nonempty residual motif. The other side uses independent primitive processes.

Two consequences distinguish the higher bands from Gumbels.

1. For r>=1, the right tail of S_r is asymptotic to exp(-x) x^(r−1)/(r!(r−1)!). Indeed −r log Gamma(r,1) has density asymptotic to exp(-x)/r! as x tends to infinity; convolution with Gamma(r−1,1) gives the extra power, and the negative and bounded portions of the first density give only lower powers. If there is a residual motif, the tournament-band right tail at x is therefore exp(-2x)(2x)^(r−1)/(r!(r−1)!) times Gamma(1−1/sqrt(2)); otherwise that factor is one. This uses the residual Gumbel's finite exponential moment at a parameter slightly larger than two, so the tail substitution is dominated.
2. As r tends to infinity in the limiting process, (S_r − (r−1−r psi(r)))/sqrt(2r) tends to a standard normal. The Gamma(r,1) term obeys a CLT and the log gives variance asymptotic to r after multiplication by r; the independent Gamma(r−1,1) term supplies another r. This is an iterated limit (first n at fixed band, then r), not a growing-support theorem for finite tournaments.
