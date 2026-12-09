# The full cubic form crosses the comparison wall

For the \(S_3\) cubic example, the [joint signed-clock proof](JOINT-CLOCKS.md) gives \(Q_A(f)>0.016\|f\|^2\) through aperture \(L_0=\log9\), and gives a negative test for the difference \(Q_A-Q_R\) immediately to its right. Those two facts are compatible. **The full \(Q_A\) is still \(>0.005\|f\|^2\) through aperture \(\log9+e^{-2100}\).** This explicit extension is intentionally tiny; the quantitative loss is from a crude Fourier-tail estimate. It is a nonabelian local positivity bound using Dirichlet GRH, not GRH for the cubic factor.

For support length at most \(\log9+0.1<\log10\), the only nonzero cubic Euler row is the first power of 7 (trace \(-1\)): 2 and 3 are totally ramified, while the trace at 5 is zero. In the normalization of the [kickoff](README.md),
\[
 Q_A(f)=\int_\mathbb R m(\tau)|\widehat f(\tau)|^2\,\frac{d\tau}{2\pi}
   +\frac{\log7}{\sqrt7}C_f(\log7),\qquad
 m(\tau)=\tfrac12\log108-\log(2\pi)+\Re\psi(1/2+i\tau).
\]
The prime coefficient in this form is \(<1\). Two elementary global bounds suffice:
\[
 m(\tau)\ge\log(2+|\tau|)-4,\qquad |\tau m'(\tau)|\le6.
\]
For the first, put \(u=n+1/2\), \(y=|\tau|\) in
\(\Re\psi(1/2+i\tau)=\psi(1/2)+\sum_{n\ge0} y^2/(u(u^2+y^2))\).
When \(y\ge1\), take \(u\le y\), bound the sum below by \(\sum 1/u-\sum u/y^2\ge\log(2y)-9/8\), and use \(\psi(1/2)>-2\). At \(y\le1\) the summands are nonnegative. The conductor minus gamma-normalization constant is positive. For the derivative use \(2\sum_{n\ge0}u y^2/(u^2+y^2)^2\). For \(y\ge1\), the terms \(u\le y\) sum to at most \(9/4\); the tail \(u>y\) is bounded by \(2y^2\sum_{u>y}u^{-3}\le2/y+1\) by the first term plus an integral. At \(y<1\) bound the \(u=1/2\) term by 1 and the remaining series by \(2\sum_{u\ge3/2}u^{-3}<2\).

If a unit test \(f\) had \(Q_A(f)\le0.005\), then its Fourier log moment would be \(<6\). For \(r=L_0/(L_0+\epsilon)\) with \(0<\epsilon\le e^{-2100}\), shrink its support while preserving its norm using \(f_r(t)=r^{-1/2}f(t/r)\), after a translation. The gamma/conductor contribution changes by at most \(6|\log r|<3\epsilon\). In the 7-translation the autocorrelation changes from \(C_f(u)\) to \(C_f(u/r)\). For \(T=e^{2000}\), split its Fourier integral at \(|\tau|=T\). Below that frequency the change is at most \(Tu(1/r-1)<T\epsilon\); above it the Fourier log-moment controls the change by \(12/\log T=0.006\). Thus \(Q_A(f_r)<0.005+3\epsilon+T\epsilon+0.006<0.012\). This contradicts the certified \(0.016\) margin at \(L_0\).

This is an explicit instance of a general aperture distinction. A pure shift operator on an interval can undergo an immediate jump when its next packet fits, as at \(\log9\). A full completed form with gamma multiplier growing like \(\log(2+|\tau|)\) and finitely many active prime shifts on each bounded aperture has **right-continuous infimum on the unit sphere under aperture variation**: near-minimizers have uniformly small Fourier tails and compact fixed time support, hence an \(L^2\)-convergent subsequence as the interval shrinks from the right. The gamma form is lower semicontinuous and each bounded prime shift is continuous in \(L^2\). The limit is on the limiting aperture; smooth form-domain density follows by shrinking slightly, then mollifying. The limit inequality in the other direction is monotonicity under increasing the support. The explicit argument above quantifies this mechanism for one window and makes clear why arbitrarily narrow hostile packets cannot by themselves rule out full positivity.

**Next use:** replace the full tail estimate by a certificate on the near-top subspace of the joint signed shift (or a low-frequency projection with controlled tails). The \(e^{-2100}\) extension is not an estimate of the true safe aperture. A useful overnight target is a fully certified bound through \(\log10\) or \(\log11\), then a structural technique that does not deteriorate exponentially with the window.
