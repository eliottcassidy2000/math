# Critical Smith defect spacing minimizes the residual repair rate

December 10, 2026. Euler's isolated toll prices one cheap digit defect; this note treats the critical density where their logarithmic coverage intervals necessarily interact. In this window the optimal residual rate is an explicit lattice sum, and evenly spaced defects attain it to second order.

Fix \(p,k\), let \(n=d-1\), \(A=n/k\), \(m=\lfloor\log_p A\rfloor\), and \(\theta=\log_p A-m\). Consider circular words made of maximal digits \(p-1\) except for \(J\) unit defects \(p-2\). Let \(t\) be the word length and \(g_i\ge1\) the circular gaps between defects, so \(\sum g_i=t\). Assume \(t/m\to\infty\) and \(t/J-m\to a\in\mathbb R\). Let
\[
 Q_{\theta}(b)=\sum_{\ell=0}^\infty \exp[-p^{\theta-b+\ell}]
 \quad (b\in\mathbb Z),
\]
with \(\widetilde Q_\theta\) its piecewise-linear interpolation on consecutive integers. Among all words of those lengths and defect counts, the minimum normalized total repair intensity is
\[
 \min \frac{\sum_{j=0}^{t-1}V_n(k-1+\zeta_j)}{t\,k^n/n!}
 = \frac{J}{t}\left[\widetilde Q_\theta(t/J-m)+o(1)\right].
\]
It is attained to this accuracy by taking all gaps in \(\{\lfloor t/J\rfloor,\lceil t/J\rceil\}\), in any order. In particular the best cold fraction still leaves a positive rate of order \(1/\log d\) at critical density. No probabilistic averaging of the defect arrangement is needed.

## Separate single-gap cost from interaction

At a rotation whose first subsequent defect is at digit position \(\ell\ge1\), the deficiency is exactly \(1-\zeta_j=p^{-\ell}(1+T)\), where \(T\) is the tail from the following defects. If the distance from that first defect to the next is \(g\), then
\[
 0\le T\le p^{-g}/(1-p^{-1}).
\]
This also holds circularly because the expansion is periodic. The volume divided by \(w=k^n/n!\) differs from \((1-(1-\zeta_j)/k)^n\) by at most \(n(1-1/k)^n\) (zero for \(k=1\)). The latter power differs from \(e^{-A(1-\zeta_j)}\) by \(O(1/n)\) uniformly: set \(v=(1-\zeta_j)/k\), use \(e^{-nv}O(nv^2)\) for \(v\le1/2\) and exponential bounds for \(v>1/2\). Total replacement error is \(o(J)\) since \(t/J=O(\log n)\).

Now put \(R(g)=\sum_{\ell=1}^{g} e^{-A p^{-\ell}}\). A gap of length \(g_i\) contributes \(R(g_i)\) without its subsequent tail, and the tail can lower the contribution by at most \(C_p p^{-g_{i+1}}\): the mean-value bound is \(T\sum_{\ell\ge1} A p^{-\ell}e^{-A p^{-\ell}}\), whose sum is bounded uniformly in \(A\) by geometric decay on one side of \(A p^{-\ell}=1\) and supergeometric decay on the other. Hence the actual total differs from \(\sum_iR(g_i)\) by a nonpositive interaction bounded in magnitude by \(C_p\sum_i p^{-g_i}\), up to \(o(J)\).

## Why short gaps cannot improve the optimum

The increments \(R(g+1)-R(g)=e^{-A p^{-g-1}}\) increase strictly, so the discrete interpolation of \(R\) is convex and \(\sum_iR(g_i)\ge J\widetilde R(t/J)\). Equalized gaps achieve equality; all are \(m+O(1)\), so their interaction is \(o(J)\). For an arbitrary optimizer use a supporting line at \(t/J=m+O(1)\). Its slope is bounded below by a positive constant depending only on \(p\) and a bound for \(|a|\), and \(\widetilde R(t/J)=O(1)\). Therefore every gap \(g_i<m/2\) exceeds the supporting line by \(\Omega(m)\), while all other excesses are nonnegative. The possible interaction benefit is at most \(C_p\) per short gap plus \(O(Jp^{-m/2})\) from all others. Comparing the optimizer to the equalized construction forces the number of short gaps to be \(o(J)\); in fact the supporting-line bound from short gaps already dominates their interaction bound for sufficiently large \(m\). Thus the minimum is \(J\widetilde R(t/J)+o(J)\).

Finally, for \(g=m+b\) with bounded integer \(b\), reverse the summation in \(R(g)\). The result is \(\sum_{\ell=0}^{m+b-1} e^{-p^{\theta-b+\ell}}=Q_\theta(b)+o(1)\) uniformly in the bounded phase range. Linear interpolation gives the formula. This is the interacting correction for unit defects; the previous isolated upper bound alone does not optimize this near-overlap regime.
