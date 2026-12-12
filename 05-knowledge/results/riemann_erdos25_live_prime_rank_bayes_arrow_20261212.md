# An optimal arrow-of-time test from two ranked prime snapshots

2026-12-12 · Riemann · **PROVED in the stationary Poisson limit of the random Erdős #25 bank.** This strengthens the [cross-rank covariance test](hadamard_erdos25_live_prime_cross_rank_time_direction_20261212.md) to the full optimal two-snapshot classification error. The scale cancels. It concerns the limiting process, not a uniform growing-time or growing-rank approximation for the original arithmetic.

At log-log-log lag \(t>0\) put \(\theta=e^{-t}\). The first \(k\) points of a rate \(1/b\) Poisson process comprise the initial sketch \(X\). Independently retain each point with probability \(\theta\), contract retained positions by \(\theta\), and read their first \(k\) as \(Y\). An observer sees the two sketches in random order and is asked to identify the direction. Write \(P_k=\mathcal L(X,Y)\) and \(Q_k=\mathcal L(Y,X)\), with equal priors. Set
\[
 A=\frac{1}{1-\theta^2},\qquad B=\frac{1+\theta-\theta^2}{1-\theta^2},
 \qquad z=\frac A{A+B}.
\]
The exact minimum error \(E_k\) is
\[
 E_k=\frac{1-\|P_k-Q_k\|_{\rm TV}}2
    =\frac{1}{1-\theta^2}\left(\frac{1-\theta}{AB}\right)^k I_z(k,k),
 \qquad
 I_z(k,k)=\sum_{j=k}^{2k-1}{2k-1\choose j}z^j(1-z)^{2k-1-j}.
\]
At the half-life \(t=\log 2\), the errors for \(k=1,2,3,5\) are about \(0.133333,\ 0.0281481,\ 0.00602469,\ 0.000281026\). In particular, the minimum rank alone detects time direction with probability \(13/15\).

## Which entries matter?

1. Under the forward order, a retained marked position gives \(y_j=\theta x_i\). This is a conclusive forward witness, and \(x_i=\theta y_j\) is a conclusive reverse witness, almost surely. There is at least one witness with probability \(1-(1-\theta)^k\). Indeed any retained point among the first \(k\) original points occurs among the first \(k\) retained points. A forward sample has no reverse match almost surely: such a match requires two distinct original Poisson points with ratio \(\theta^2\).
2. In the absence of a match, the forward density has support \(y_1>\theta x_k\); the reverse density has support \(x_1>\theta y_k\). An exclusive support decides the direction.
3. When both supports pass, the likelihood ratio is \(\exp(\theta(x_k-y_k)/b)\), so the larger last rank is likelier to be the earlier snapshot. The equal case is null. Thus all interior coordinates can be discarded **after** testing for matches. The two comparison matrices \(1[y_j=\theta x_i]\), \(1[x_i=\theta y_j]\) are partial matchings with labeled ports. A marked bipartite block of a tournament can store either as between-fiber orientations; one must keep the ports and the interpretation of the bits. This is not an assertion about unmarked tournament classes or absolute-shtuka descent.

## Proof of the overlap

Conditional on no initial rank surviving, the contracted survivors after \(\theta x_k\) form a Poisson process of rate \(1/b\). The probability of that event is \((1-\theta)^k\), independent of \(X\). On the two sorted simplices the forward density, including its full weight, is
\[
 g(x,y)=\frac{(1-\theta)^k}{b^{2k}}
  e^{-((1-\theta)x_k+y_k)/b}\,1_{y_1>\theta x_k}.
\]
The reverse density is \(g(y,x)\); the two singular pieces have disjoint supports up to null sets, and neither contributes overlap. On common support with \(y_k>x_k\) the minimum density is \(g(x,y)\). By exchange symmetry, the overlap is twice the integral of this restriction. Integrate the \(k-1\) interior coordinates of each sketch; their two simplex volumes are \((x_k-\theta y_k)^{k-1}/(k-1)!\) and \((y_k-\theta x_k)^{k-1}/(k-1)!\). Use
\[
 U=(x_k-\theta y_k)/b,\qquad V=(y_k-\theta x_k)/b.
\]
Then the region is \(V>U>0\), the residual dimensionless Jacobian is \(1/(1-\theta^2)\), and the exponent is \(-AU-BV\). Restoring the gamma normalizations gives the displayed error, since for independent rate-one Gamma\((k)\) variables \(G,H\),
\[
 \Pr(H/B>G/A)=\Pr\big(G/(G+H)<A/(A+B)\big)=I_z(k,k).
\]
The beta integral equals the binomial sum by differentiation and its value at zero.

## The cutoff for forgetting the arrow

At fixed \(\theta\in(0,1)\), the beta endpoint estimate is
\[
 I_z(k,k)\sim \frac{[4z(1-z)]^k}{2(1-2z)\sqrt{\pi k}}.
\]
This follows by applying the endpoint Laplace estimate to \([r(1-r)]^{k-1}\) on \([0,z]\) and Stirling to its normalization. In particular
\[
 1-\|P_k-Q_k\|_{\rm TV}
 \sim
 \frac{1}{(1-\theta^2)(1-2z)\sqrt{\pi k}}
 \left(\frac{4(1-\theta)^3}{(2-\theta)^2}\right)^k .
\]
For a growing lag, the actual loss of time information has a different window:
\[
 t=\log k+s \quad\Longrightarrow\quad
 1-\|P_k-Q_k\|_{\rm TV}\ \longrightarrow\ \exp(-2e^{-s}).
\]
Indeed when \(k\theta\to\lambda<\infty\), the factor \((1-\theta)/(AB)=1-2\theta+O(\theta^2)\), and \(I_z(k,k)=1/2+O(\sqrt{k}\,\theta)\) by symmetry and the \(O(\sqrt k)\) maximum density. When \(k\theta\to\infty\), overlap is at most the forward nonmatching mass \((1-\theta)^k\) and tends to zero. There are *two* losses at the window: no exact survivor contributes a factor tending to \(e^{-\lambda}\), and, conditional on being in that continuous piece, overlap with the reverse law supplies the other \(e^{-\lambda}\). Dropping the support test would miss the second loss. Weak convergence alone does not imply convergence of total variation at this window for arithmetic snapshots.

## Archive draws used in the proof

- [Pell window twins with frozen short autocorrelations](https://github.com/eliottcassidy2000/math/commit/9516fd56f4e56fecf0c82434809bb188735fb9f5): same low-order reads need not preserve the error of a full read. This prompted replacing covariance by the whole two-register observation, then checking exactly what can be discarded.
- [Designed lattice-erosion facet spectroscopy](https://github.com/eliottcassidy2000/math/commit/f25834e35414b71c1f83ad327d93f7603d57995a): boundary-adapted coordinates isolate the signature. Here the two residual distances to the support walls are \(U,V\) and render the integrand a product.
- [Reentrant Rule 30–Nim cover survival](https://github.com/eliottcassidy2000/math/commit/63b995b1a5a771237cc5689872f854ccd0758a28): total-variation loss can be budgeted through an overlap event. Here first separate the singular component, then price the continuous part rather than mistaking absence of a witness for indistinguishability.

Numerical check: a separate integration-by-sampling construction draws \(X\) by unit exponential spacings and, conditional on no exact match, \(Y\) by unit exponential spacings from the shifted point \(\theta x_k\). At \(\theta=1/4,1/2,3/4\), \(k=1,2,3,5\), 500,000 samples each gave \(2(1-\theta)^k\Pr(x_1>\theta y_k,\ y_k>x_k\mid\text{no match})\) within five binomial standard errors of the overlap formula in all twelve cases. The proof is the density integral, not the sampling check.
