# A finite arithmetic Laguerre test for RH and Dirichlet GRH

A direct reciprocal read removes both the Gaussian and the numerator from the radius test. For any primitive Dirichlet character chi (with zeta handled as the principal conductor-one case), take
\[
D_\chi(w)=\frac1{L(1/2+(1+w)/(1-w),\chi)}
         =\sum_{k\ge0}d_{\chi,k}w^k.
\]
The disk maps onto Re s>1/2. Its poles are exactly the images of right-of-center zeros; the pole of zeta becomes a *zero* of the reciprocal and causes no difficulty. Thus the Taylor radius is at least one exactly when that character satisfies GRH. This is the same arithmetic obstruction as in the crossed cusp, with the reversible numerator and the analytic left-tail part removed.

The coefficient itself is one absolutely convergent signed packet:
\[
d_{\chi,k}=\sum_{n\ge1}\frac{\mu(n)\chi(n)}{n^{3/2}}
       \{L_k(2\log n)-L_{k-1}(2\log n)\},
\]
using L_{-1}=0 and L_k the ordinary Laguerre polynomial. This follows from the reciprocal Dirichlet series near w=0 and the generating function of Laguerre polynomials. It needs no values of L at potentially unknown zeros.

## Unconditional explicit finite cutoff

Write the brace as [w^k] exp(-2 log(n) w/(1-w)). For |w|=r<1, the largest real part of -w/(1-w) is r/(1+r), attained at -r. (For w=r e^{i theta}, the expression is (r^2-r cos theta)/(1-2r cos theta+r^2), decreasing in cos theta.) Cauchy's coefficient bound at r=1/5 gives absolute value at most 5^k n^(1/3). Thus truncating after N costs at most
\[
6\,5^k N^{-1/6}.
\]
For example N=ceil(exp(6(log 5+2)(k+1))) ensures O(e^-2k) error. This is an explicit finite read uniformly in chi, not a claim of polynomial-time evaluation. Such errors do not change any subexponential-growth test.

## One-sided tests without a Siegel-zero exception

For a real character, either d_{\chi,k}<=C_epsilon(1+epsilon)^k for every epsilon>0, or the same inequality for its negative, is equivalent to GRH for that character. If its radius R<1 then there is no positive real singularity w=R: positive w lies over the absolute Euler-product half-plane. Adding an assumed geometric upper bound to the negative coefficients would produce a nonnegative power series of radius R. It must be singular there by the real-axis singularity argument in the preceding crossed-phase note. This argument works even if the offending L-zero is real: its Cayley image lies on the negative radius, since Re s<1. Use both real and imaginary projections for a complex character; an upper bound on each projection suffices (and either chosen sign on each works), because a pole of the complex series cannot disappear from both projections. Each projected series is holomorphic near every positive real w<1.

Thus the full GRH family can be stated with an exact fixed-address arithmetic packet and one inequality per real projection. No cancellation estimate for the packet is proved here.
