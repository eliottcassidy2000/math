# The finite-prime height–kernel frontier in BSD Chapter 15

This sharpens [the joint block/height optimization](https://github.com/eliottcassidy2000/math/blob/5d171237129c06631a36102a620f5350578abbc8/research/gauss-bsd-auxiliary-block-weighted-joint-optimum.md) by keeping each prime separately and combining it with [the direct one-cut ordinary-model construction](https://github.com/eliottcassidy2000/math/blob/454fcaa16982cbea5543211d067387c8136446a8/research/heraclitus-bsd-ch15-fused-kernel-certificate-one-precision-charge.md). The formulas are about the [manuscript's Chapter 15 auxiliary budget](https://www.alphaxiv.org/abs/2612.birch-and-swinnerton-dyer-rank-conjecture.pdf#page=883). In the direct variant, applicability to the arithmetic proof is conditional on reapplying the manuscript's transfer to the block itself.

## The fused Newton shape

In one block use scaled variables \(A,C\) for the q-adic and \(\Phi_q\) exponents, with \(K\) as the scale. In the direct unpowered field-test substitution, the marker lies in \((q,f,u,v^q)\). Modulo the three target powers of \(f,u,v\), the surviving non-q choices consume at most
\[
 y_q K=\bigl(0.03n+e_n+e_{qn}/q\bigr)K
\]
up to the integer rounding already in the manuscript. Consequently the forbidden exponent region has interior
\[
 A<\rho K,\qquad A+C<(\rho+y_q)K,
\]
with nonnegative coordinates. This is a trapezoid, not the rectangle from the intermediate powered-marker certificate. A linear termwise cut with positive normal \((r,1)\) must have intercept parameter at least \(\max(\rho+y_q,r\rho+y_q)K\), its support at the top corners. The excluded triangle area, after dividing by \(K^2\), is therefore at least
\[
  \frac{\max(\rho+y_q,r\rho+y_q)^2}{2r}.
\]
If \(y_q\ge\rho\) this is minimized at \(r=y_q/\rho\), with area \(2\rho y_q\). For \(y_q<\rho\), the optimum is \(r=1\), with area \((\rho+y_q)^2/2\). In the manuscript the first regime holds, since \(0.03n>\rho\). The direct improvement thus replaces the *jet threshold* \(n/20\) by the actual sum \(y_q\); it does not magically delete \(\rho\) from the weighted determinant. For finite integer powers one can use \(\rho+\delta,y_q+\delta\) with arbitrarily small fixed \(\delta>0\) and round all intercepts outward. Let \(K\) grow before removing that margin. Separation of the convex Newton region from the open forbidden trapezoid gives the same leading bound for an all-powers termwise monomial certificate, exactly as in the rectangular case.

## Keep the finite prime bank instead of replacing q+1 by q

Write \(c=49/50\), \(w_q=\log(q)/(q+1)\), \(z_q=(q+1)/L_q\) for the inverse block length rescaled at \(q\). After fixing a finite prime set and letting the auxiliary degree grow, charge just the q-dependent coefficient-height term \(H\), not the fixed archimedean constant. The weighted index and prime-credit expressions are
\[
 H=4\rho\sum_q w_q y_q z_q^2,\qquad C=c\rho\sum_q w_q z_q.
\]
For the existing separate transfer take \(y_q=n/20\); for the fused comparison use the actual \(y_q\) above when its transfer is available. Let \(T_y=\sum_q w_q/y_q\). Cauchy–Schwarz gives the exact relaxed frontier
\[
   C\le \frac c2\sqrt{\rho T_y H}.
\]
Equality means \(y_q z_q\) is constant across all named primes. The degree constraint is simply \(4y_q z_q\le1\); hence the entire frontier through \(H=\rho T_y/4\) is attainable with real block lengths in the large-auxiliary-degree model (at the endpoint use a limit if rounding requires slack). It is not necessary to lose finite-prime information by forcing \(L_q\) to be proportional to \(q\).

The maximizer of \(C-H\) has \(y_qz_q=c/8\) at every prime, spends exactly half the credit on height, and gives
\[
  (C-H)_{\max}=\frac{c^2\rho}{16}\sum_q\frac{\log q}{(q+1)y_q}.
\]
Its every-prime degree ratio is \(c/2=49/100\). Completing the square gives the exact integer loss from a proposed \(L_q\): subtract
\[
 4\rho w_qy_q(q+1)^2\left(\frac1{L_q}-\frac{c}{8y_q(q+1)}\right)^2.
\]
Choose the adjacent integer whose reciprocal is closer to the relaxed optimum, subject to the degree cap. For sufficiently large primes both adjacent integers satisfy the cap, and the optimizer displaces at most one unit; the loss is \(O(\rho\log(q)/(y_q^3(q+1)^3))\). Thus the first finite-prime correction comes from the actual \(q+1\), not from integer rounding. The formulas quantify the tradeoff between the same two existing resources, not a replacement for the global comparison or a new proof of rank equality.
