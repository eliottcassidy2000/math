# A signed fifth-order correction from a legal finite tail splice

Fix rational r>=1, let A tend to infinity through positive rational widths and start the tail at a=A/r². Put h=r/(r+1) and L=A/h. For the exact ordered-bin construction, a rational continuation achieves normalized deficit at most
```
F(1/r²) + h^5 (4/5 - 1/r) A^-2 + O_r(A^-3).
```
In unnormalized units this is a correction of order A^-5. It is constructive, not a lower bound on the optimal finite deficit. In particular at r=1 the attainable normalized deficit is at most F(1)-1/(160 A²)+O(A^-3): the finite model can do strictly better than its limiting value. Euler's [nonnegative limiting regret](https://github.com/eliottcassidy2000/math/blob/5790ff0e55e60ade295cf0fcc72d76b76b38a96a/research/absolute-shtuka-ordered-bin-clock-exact-regret.md) does not price this correction.

## Exact accumulated finite credit on the reciprocal clock

At index t=r+j, the clock has A_t=L t/(t+1), state beta=t^-2 and next fraction p=(t+1)^-2. In local A_t³ units the exact stage deficit is p²/(beta+p/A_t²), rather than the continuum cost p²/beta. The correction ratio p/(beta A_t²) is exactly L^-2 at every stage. Discounting to the initial A³ units, the continuum cost minus exact cost at step t is therefore
```
(A/A_t)^3 * (p²/beta) / (1+L²)
 = h³ / [(1+L²) t(t+1)] .
```
It telescopes. Through departures r,r+1,...,T−1 the total credit is exactly
`h³(1/r−1/T)/(1+L²)`, or `h^5 /(r A²)+O_r(A^-3)` if T=L+O(1).

## Splice to equal thin widths before the last admissible shock

Choose T in r+nonnegative integers maximal such that T+1<=L. All clock departures to T are legal, and the width a_T=L/[T(T+1)] satisfies a_T A_T=L²/(T+1)^2>=1. Now keep appending width b=a_T, fixed, which remains legal at every later step. Put B=A_T and x=bB=1+O_r(A^-1). At each cumulative total u>=B the equal-width exact deficit is
```
b/[u(u+b)(1+u(u+b))].
```
When b=O(B^-1), the infinite sum is
```
1/(3B³) - 1/(5B⁵) + O(B^-7).
```
To see this, write z=u(u+b), then 1/[z(1+z)]=z^-2−z^-3+O(z^-4). For k=2,3 compare b z^-k to the integral of v^-2k over [u,u+b]. Both differ from b(u+b/2)^(-2k) by O(b³ u^(-2k-2)); the total error is O(b² B^(-2k-1)). The remainder sum is O(B^-7). Finite rational tails can approximate the infinite objective arbitrarily well: truncate at cumulative width tending to infinity, where the stopping deficit and the omitted sum both tend to zero.

Relative to the limiting clock payoff F(x/B²), this equal-width tail has an excess in local B³ units of
`(x-1/5)/B²+O(B^-3) = (4/5)/B² + O_r(A^-3)`,
using the exact first-order slope of F. Discounting to starting units makes the coefficient `(4/5)h^5 A^-2`. Subtract the accumulated interior credit to get the claimed coefficient. All widths are rational for the stated r and A; no irrational switch needs rounding.
