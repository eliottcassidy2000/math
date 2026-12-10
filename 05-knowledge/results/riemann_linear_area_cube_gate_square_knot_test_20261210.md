# A linear integer area with cube gates gives a square-knot RH test

The [positive square-gate area](riemann_one_sided_integer_area_positive_square_gate_weights_20261210.md) used a quadratic weight \((N-n)^2\); the seminar also obtained a fractional \(5/4\)-power variant. Changing the gate itself gives a **linear** weight and keeps the test entirely rational on square knots.

Define
\[
a_3(n)=\prod_{\substack{p>2\\p^3\mid n}}(1-p^{-2}),\qquad
A_1(N)=\sum_{n\le N}(N-n)a_3(n),\qquad
D(N)=A_1(N)-\frac{16}{31\zeta(5)}N^2+\frac4{\pi^2}N .
\]
Then RH is equivalent to either consistently chosen one-sided envelope
\[
\pm D(m^2)\le C_\epsilon (m^2)^{1/2+\epsilon}
\qquad(\text{all sufficiently large }m,\ \text{every }\epsilon>0).
\]
The positive weights are between \(8/\pi^2\) and 1. The two main terms can be made rational with an error much smaller than the envelope. This is a reformulation, not a proof of the bound.

## The forward bound with one integration

The ordinary Dirichlet series of \(a_3\) on \(\Re s>1\) is
\[
H(s)=\frac{\zeta(s)}{\zeta(3s+2)(1-2^{-3s-2})}.
\]
Indeed \(a_3(n)=\sum_{d^3\mid n,\ d\ {\rm odd}}\mu(d)/d^2\). In Mellin inversion for \(A_1(X)\) the integrand is \(H(s)X^{s+1}/[s(s+1)]\). Shift to \(\Re s=-1/2+\delta\) for small fixed \(\delta>0\), assuming RH. The residues at \(s=1,0\) are respectively \(16X^2/(31\zeta(5))\) and \(-4X/\pi^2\). The functional equation and the absolutely convergent line on the other side give \(|\zeta(-1/2+\delta+iT)|\ll_\delta (1+|T|)^{1-\delta}\). On the shifted denominator line \(\Re(3s+2)=1/2+3\delta\), the usual RH logarithm estimate gives \(1/\zeta=O_{\delta,\eta}((1+|T|)^\eta)\) for every \(\eta>0\). Taking \(\eta<\delta\), the integrand is absolutely integrable, even with just the two elementary Perron factors \(s(s+1)\).

For the last estimate one only needs the elementary fixed-strip consequence of RH: bound \(\log\zeta\) on a line strictly right of \(1/2\) by \(O(\log T)\) via a zero-free disk and Borel–Carathéodory, then interpolate against the bounded logarithm on a line right of 1. At any fixed intermediate line this gives \(O((\log T)^c)\) with \(c<1\), hence the stated subpolynomial bound. The interpolation can be localized about height \(T\) with a Gaussian factor, avoiding the pole at 1. This proves \(D(X)=O_\epsilon(X^{1/2+\epsilon})\).

## Converse from squares alone

The cumulative weighted count is \(C X+E(X)\), with \(C=32/(31\zeta(5))\) and
\[
E(X)=-\sum_{d\ {\rm odd}}\frac{\mu(d)}{d^2}\{X/d^3\}=O(1).
\]
Thus \(D'=E+4/\pi^2\) almost everywhere is bounded. Adjacent squares are \(O(\sqrt X)\) apart, so a one-sided bound at the knots carries to all real \(X\) with error \(O(\sqrt X)\). Positive Laplace integration then yields the same one-sided envelope of order \(t^{1/2-\epsilon}\) for
\[
\sum_{n\ge1}a_3(n)e^{-nt}-C/t+4/\pi^2.
\]
Its Mellin transform before centering is \(\Gamma(s)H(s)\). The centering removes the poles at 1 and 0. There are no real poles in \((-1/2,0)\), and every zeta zero with real part greater than \(1/2\) gives an uncanceled pole at \(s=(\rho-2)/3\) in that strip. Apply the [one-sided nonnegative-transform principle](prime_wheel_mobius_sparse_edge_signed_oscillation_20261210.md) to exclude those poles; the zeta functional equation completes the converse.

## An exact rational comparator

At \(N=m^2\), use \(J=\lceil N^{1/3}\rceil\) and the rational approximations
\[
Z_5(J)=\sum_{j\le J}j^{-5}+\frac1{4J^4},\qquad
Z_2(J)=\sum_{j\le J}j^{-2}+\frac1J .
\]
Their errors are \(O(J^{-5})\) and \(O(J^{-2})\) by integral comparison. Therefore the rational baseline \(16N^2/(31 Z_5(J))-2N/(3Z_2(J))\) differs from the exact baseline by \(O(N^{1/3})\), harmless. To compute the area, use
\[
A_1(N)=\sum_{\substack{d\le N^{1/3}\\d\ \mathrm{odd}}}
\frac{\mu(d)}{d^2}\left(Nm_d-d^3\,\frac{m_d(m_d+1)}2\right),
\qquad m_d=\lfloor N/d^3\rfloor .
\]
So the one-sided test uses \(O(N^{1/3})\) rational summands at each square knot, with no fractional powers of the individual lags. It is a deliberately altered counting observable, not the integrated prime count.
