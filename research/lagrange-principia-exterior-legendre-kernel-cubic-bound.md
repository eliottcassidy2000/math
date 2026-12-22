# Endpoint Legendre kernel lowers the smoothed cubic carry constant below 15

**Proved in the unrestricted signed integer carry model.** Let tau=log(17)/log(81/64) and let z_* be the positive root of
`sum_{m>=1} z_*^m/(m!)^2 = 1`.
Then
`limsup L_min(r)/r^3 <= tau/z_* < 59/4`.
This refines the [smoothed-tail box estimate](https://github.com/eliottcassidy2000/math/blob/3d132c330dc24158328098b332d20faba5201a41/research/lagrange-principia-smoothed-carry-cubic-upper-21.md). The improvement is to evaluate the ramp directly with the exterior kernel, instead of going from L1 to a supremum and independently applying Chebyshev. It uses the same signed model and does not treat a pinned phase.

## Direct evaluation of the prefix

Use the same b, fixed prefix, exterior geometric demand, grid I on [u,u+M], and box average with w=ceil(sqrt(r)), now taking M=ceil(Cr^3) for fixed C>0. For a test polynomial p let Q(x)=w^(-1) sum_{h=0}^{w-1}p(x+h), and write S=sup_[u,u+M]|p| and S_Q=sup_[u,u+M]|Q|. As in the smoothed proof, S_Q=(1+o(1))S. On the *whole* interval [0,u+M+w-1] Chebyshev extrapolation gives sup |p|=O_C(S) because u=O(r); rescaled Markov then gives sup |p'|=O_C(S/r). Consequently p and Q differ by o(S) uniformly on the ramp. The signed exterior functional on p is O_C(bS), by the same summable geometric estimate. The Legendre and trapezoidal bounds from the smoothed proof give
`sum_{j in I}|Q(j)| >= (Cr-O_C(1))S_Q`
and
`integral |Q| <= sum_{j in I}|Q(j)|+O_C(S_Q)`.
Combining these facts shows that the exterior functional and the error of switching from p to Q on the ramp cost o(1) times b sum_I|Q|, uniformly in p.

Let P_k be the ordinary Legendre polynomial. Evaluating the polynomial reproducing formula at u-d, d>=1, and using |P_k|<=1 on [-1,1] gives

    |Q(u-d)| <= K_r(d) integral_u^{u+M}|Q(x)| dx,
    K_r(d) = (1/M) sum_{k=0}^{r-1} (2k+1) P_k(1+2d/M).

Here P_k(-x)=(-1)^k P_k(x), and the values in the displayed upper bound are nonnegative. This formula evaluates the degree-<r polynomial at an exterior point exactly before bounding the integration kernel; the identity is not a claim that a worst-case polynomial occurs simultaneously for all d. Since the integral prefix carries lie in [0,b], its cost normalized by b sum_I|Q| is at most (1+o(1)) sum_{d=1}^{u} K_r(d).

## The series limit

For integer k and x>=0, differentiating Rodrigues's formula, or directly expanding it, gives
`P_k(1+2x) = sum_{m=0}^k binom(k,m)binom(k+m,m)x^m`.
For fixed m, the product of binomial coefficients equals
`prod_{i=0}^{m-1}(k-i)(k+1+i)/(m!)^2`,
which is at most `[k(k+1)]^m/(m!)^2`. The resulting term after summing over d and k is bounded by a constant depending on C times `(13/C)^m/(m!)^2` for all large r, because u<=13r, k(k+1)<=r^2, and M>=Cr^3. This summable majorant permits taking the limit termwise. The Riemann sums in d/r and k/r, with limsup u/r<=tau, yield

    limsup_r sum_{d=1}^{u} K_r(d)
      <= (1/C) sum_{m>=0} (1/(m!)^2)
         [integral_0^tau (t/C)^m dt] [integral_0^1 2v v^(2m) dv]
       = sum_{m>=0} (tau/C)^(m+1) / ((m+1)!)^2.

Equivalently the right side is I_0(2 sqrt(tau/C)) - 1. For every C>tau/z_* choose a constant box radius factor kappa strictly between this bound and 1. Convex separation now fits the exact real moments with smoothed amplitude kappa b. For w tending to infinity the edges cost (17+128/w)kappa b, leaving a fixed fraction of b for the [integer quotient rounding](https://github.com/eliottcassidy2000/math/blob/ef477d3ba48560360df5f8c013ae5534f7f44c13/research/principia-critical-carry-integer-cubic-upper.md), whose edge error is o(b). Thus every such C works with length Cr^3+O(r), giving the stated limsup. For the rational check at C=59/4, tau<3007/250 by the integer inequality 81^3007>17^250 64^3007. At z=(3007/250)/(59/4), sum the first five terms of the root series and bound the rest by a geometric series with ratio z/36; the result is less than 999/1000. Strict inequality and continuity give tau/z_*<59/4.

The gap remaining here: the positive endpoint kernel bounds L1 dual evaluations but need not give the exact extremal norm. A signed comparison or an extremizer attaining the aligned endpoints would be needed to extract a matching constant. None of this checks pinned phase or Collatz descent.
