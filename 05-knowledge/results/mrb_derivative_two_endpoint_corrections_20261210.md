# MRB derivative roots: the two signed endpoint corrections

December 10, 2026. This answers the two-endpoint comparison left in the [Poisson median law](mrb_derivative_poisson_median_20261210.md). The correction from the first omitted upper band dominates, so the MRB derivative root lies strictly to the right of the reference median root for large order. Keeping the dominant Poisson tail exact isolates the opposite correction from the first missing lower band. This is an analytic result about roots, not an arithmetic result on \(M(1)\).

Use \(u_j=\log(j)/j\), \(a=u_2=u_4\), \(B=u_3/a>1\), \(L=u_5/a<1\), and \(L_0=u_6/a<L\). Let \(k=m+1\), and write \(F_k,f_k,Q_k=1-F_k\) for the CDF, density, and upper tail of \(\mathrm{Gamma}(k,1)\). Let \(\mu=\mu_m\) satisfy \(F_k(\mu)=1/2\), and \(r_m\) be the unique real zero of \(H^{(m)}\). Let \(I(z)=z-1-\log z\). Then
\[
 r_m+\frac{\mu}{a}
 =
 \frac{Q_k(B\mu)}{2a f_k(\mu)}
 -
 \frac{L^k e^{(1-L)\mu}}{2a(1-L)}(1+o(1)).
\]
In particular
\[
 r_m+\frac{\mu}{a}
 \sim \frac{B^k e^{-(B-1)\mu}}{2a(B-1)}>0.
\]
The first term in the two-term formula is exact: for integer \(k\), \(Q_k(B\mu)=e^{-B\mu}\sum_{j=0}^{k-1}(B\mu)^j/j!\). Replacing that exact term by just its leading asymptotic would bury the smaller correction under polynomial relative errors of the larger one.

## Separate the discrepancy before Taylor expansion

In the normalized median variable \(x=-az\), the signed gamma transform is
\[
 2F_k(x)-1-P_k(x)+Q_k(Bx),
\]
where \(P_k(x)\) is the gamma mass omitted from the positive band below \(x\). In the rescaled rate coordinate \(s=u/a\) the omitted set lies below \(L\) and contains the entire gap \((L_0,L)\). Thus
\[
 P_k(\mu)=F_k(L\mu)+O(F_k(L_0\mu)).
\]
The gap \((L_0,L)\) is literal: the positive bands begin with \([u_5,a]\) and then \([u_7,u_6]\). The sign of \(Q_k\) is positive because the negative reference interval \((a,\infty)\) was cut off at \(u_3\).

By the previous median law \(\mu=k+O(\sqrt k)\) and \(x_*=-ar_m=\mu+o(1)\). Uniformly within one of \(\mu\) the endpoint masses and densities have logarithmic rates \(-k I(L)+o(k)\) and \(-k I(B)+o(k)\), by Stirling and the one-sided estimates below. The same bounds hold for their derivatives: \(Q_k(Bx)'=-B f_k(Bx)\) and \(P_k'\) follows under the integral by multiplying the density in \(s\) by \(k/x-s=O(1)\) on the omitted range. Since \(f_k(\mu)=e^{o(k)}\) and \(f_k'/f_k=O(1)\) there, the mean-value and Taylor estimates give
\[
 x_*-\mu=\frac{P_k(\mu)-Q_k(B\mu)}{2 f_k(\mu)}
                +O(e^{-2kI(B)+o(k)}),
\]
using \(I(B)<I(L)\) to bound the initial displacement. More explicitly the transform derivative there is \(2f_k(x)\) plus exponentially small terms, yielding \(|x_*-\mu|\le e^{-k I(B)+o(k)}\); re-expanding the reference term and both discrepancy terms gives the displayed quadratic-scale error.

The strict rate order
\[
 I(B)<I(L)<2I(B)
\]
can be checked without floating point. Logarithm bounds (e.g. the rational series used in the preceding note) give \(1.056<B<1.057\) and \(0.928<L<0.929\). For example \(\log2\in(.693147,.693148)\), \(\log3\in(1.098612,1.098613)\), and \(\log5\in(1.609437,1.609438)\) follow with 40 terms and the first omitted term divided by \(1-((j-1)/(j+1))^2\). For \(I(1+z)\), the alternating quadratic and cubic terms give \(0.00150<I(B)<0.00163\). For \(I(1-z)=\sum_{\ell\ge2}z^\ell/\ell\), the quadratic and cubic terms give \(I(L)>0.00263\) and the geometric upper bound gives \(I(L)<0.00280\). Moreover \(I(L_0)>I(L)\) by strict decrease on \((0,1)\). Thus the Taylor error and all positive bands further down are exponentially smaller than the \(L\) correction.

## The endpoint factors

For \(t=B\mu\), \(f_k(t+y)/f_k(t)=e^{-y}(1+y/t)^{k-1}\) tends pointwise to \(e^{-(1-1/B)y}\) and is bounded by a common integrable exponential. Therefore \(Q_k(B\mu)\sim f_k(B\mu)/(1-1/B)\). For \(t=L\mu\) use the analogous left ratio \(f_k(t-y)/f_k(t)\) for \(0\le y\le t\); its limit is \(e^{-(1/L-1)y}\) and it has the same type of integrable bound. This gives \(F_k(L\mu)\sim f_k(L\mu)/(1/L-1)\). Dividing by \(f_k(\mu)\) yields the stated exact-first-tail expansion and its positive leading equivalent.
