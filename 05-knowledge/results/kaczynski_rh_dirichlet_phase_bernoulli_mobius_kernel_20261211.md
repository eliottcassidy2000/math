# A one-row Möbius–Bernoulli kernel for the crossed RH and GRH phases

The recovered phase can be read by an absolutely convergent arithmetic series with one summation index, rather than by a frequency integral or a double Euler expansion. Let chi be a primitive nonprincipal Dirichlet character of conductor q, or the zeta case chi=1,q=1. Define
```
B_chibar(u)= u [sum_{a=1}^q chibar(a)e^(-a u)]/(1-e^(-q u))
                       - 1_{q=1},
F_chi(X)=sum_{n>=1} mu(n)chi(n)/n * B_chibar(X/n),    X>0.
```
Then its Mellin transform on -1<Re s<0 is exactly
```
integral_0^infty F_chi(X) X^(s-1) dX
      = Gamma(1+s) L(1+s,chibar)/L(1-s,chi).
```
Equivalently F_chi(e^x) is a Gamma-smoothed version of the crossed cusp phase on the real axis. GRH for this L-function (RH at q=1) is equivalent to
```
F_chi(X) = O_(chi,epsilon)(X^(-1/2+epsilon)) for every epsilon>0.
```
This is an exact arithmetic reformulation, not a proof of the bound. For general chi the output is complex; no positivity or one-sign criterion is asserted there.

## Direct derivation and no aliasing

The finite residue sum is the geometric summation of sum_{a>=1} chibar(a)e^(-a u). Its constant at u=0 is zero for nonprincipal chi and one for q=1, giving B_chibar(u)=O_q(u) at zero. At infinity it is exponentially small for nonprincipal chi and tends to -1 in the zeta case. Thus the defining sum converges absolutely at every X (the large-n terms are O_q(X/n²)), and the Mellin integrals and sums exchange absolutely in the given strip. Termwise, changing X to nu gives n^s times the Mellin transform of B. For nonprincipal chi this is Gamma(1+s)L(1+s,chibar) by geometric summation first for Re s>0, then analytic continuation through Re s=0. In the zeta case the subtracted 1 is exactly the regularizing constant: split at u=1, subtract it on (0,1) in the continued transform, and add the analytically continued 1/s term; on the strip that equals subtracting 1 on (1,infinity) as well. Now the n terms sum to 1/L(1-s,chi).

The zeta pole at s=0 cancels in the ratio. There is no numerator cancellation of a denominator zero at s=1-rho when Re rho<1: L(2-rho,chibar) lies in the absolute Euler product region, and Gamma has no zeros. The functional equation and conjugation symmetry show that a pole with 0<Re s<1/2 is present if GRH fails. Conversely under GRH the usual zero-free-strip polynomial bounds for L and its reciprocal on any fixed margin allow Mellin inversion to shift to Re s just below 1/2; Gamma supplies exponential decay in the imaginary part. This proves the displayed bound. If that bound holds, the Mellin integral itself is analytic up to every margin below 1/2 and rules out those poles. This is the same directional phase obstruction, with no spatial-period aliasing.

## A positive averaging interpretation, but of a signed cumulative sum

At q=1 write M_1(u)=sum_{n<=e^u} mu(n)/n, zero for u<0, and H(x)=e^x/(exp(e^x)-1)-1. Then
```
F_1(e^x)= integral_R M_1(u) H'(x-u) du.
```
This is integration by parts in the Stieltjes sum, with the n=1 atom included. The kernel -H' is an explicit positive probability density. Thus the test is a positive average of the *signed* Mertens cumulative function, with an overall minus sign, not positivity of a covariance. For example the unconditional left-hand expansion begins F_1(X)=-X/(2 zeta(2))+O(X²).

## Exact Bernoulli reads and a compensated finite cutoff

Put B_chibar(u)=sum_{m>=1} beta_m u^m at zero. The coefficients are
```
beta_m = q^(m-1)/m! * sum_{a=1}^q chibar(a) B_m(1-a/q),
```
with the ordinary Bernoulli numbers divided by m! when q=1. For |X|<2 pi/q, absolute expansion gives the exact moment series
```
F_chi(X)=sum_{m>=1} beta_m X^m/L(m+1,chi).
```
There is also a useful real-X cutoff: for N>=qX and any M>=1 it is **not** necessary to retain the raw 1/n² tail to power accuracy. Keep n<=N exactly and replace the remaining Bernoulli expansion by
```
sum_{m=1}^M beta_m X^m [1/L(m+1,chi)-sum_{n<=N} mu(n)chi(n)/n^(m+1)].
```
The error is O_q((qX/(2N))^(M+1)): use a Cauchy circle of radius 2/q, then sum the absolutely bounded Taylor remainder over n>N. Thus a cutoff proportional to qX plus O(log X) moment corrections gives any fixed power precision unconditionally. The open step is uniform cancellation of this arithmetic read to the critical rate.

## Sparse exact tests: squares, prime powers, and any polynomial clock

For every fixed integer j>=1, ordinary differentiation of the absolutely convergent arithmetic sum gives
```
F_chi^(j)(X) = O_(q,j)(X^-j)   (X>=1).
```
Indeed B^(j)(u) is bounded on 0<=u<=1 and decays exponentially times a polynomial on u>=1, and the differentiated weight is n^(-1-j). Split at n=X and use dyadic subintervals below X. Therefore the same GRH bound is equivalent to its restriction to any fixed positive integral power sequence X=n^d: interpolate at k consecutive nodes near X with k>d/2. Their spacings are comparable to X^(1-1/d), so the fixed-degree interpolation coefficients are uniformly bounded, and the remainder is O(X^-k/d). Squares even work by nearest sample and the first derivative; no higher-order machinery is needed there.

It is also equivalent on every fixed prime-power clock X=p^d. The classical [Baker–Harman–Pintz prime-gap bound](https://www.cambridge.org/core/journals/proceedings-of-the-london-mathematical-society/article/abs/difference-between-consecutive-primes-ii/2EF13261B3B25458A25F41ED74AA2FC2) supplies k well-separated prime arguments in disjoint proportional boxes at distance O_k(p^theta) around the corresponding p, theta=.525. This gives k powered nodes with mutual gaps comparable to X^(1-(1-theta)/d) and bounded interpolation coefficients. The error is O(X^-k(1-theta)/d), so any fixed k>d/[2(1-theta)] suffices. In particular ordinary primes require only the two nearest bracketing primes and linear interpolation; its product remainder is O(X^(-2(1-theta))). These are exact sparse sampling reductions, not cancellation estimates at the selected knots.

Archive prompts: the Bernoulli B4 residue-six corner sum (f2cb7d77), the 1/42 formal-group Bernoulli mark (b7c7bb4e), and smooth averaging of good periods (a1e944f2). They suggested retaining the finite residue regulator, then replacing the outer tail by exact Taylor moments rather than dropping it.
