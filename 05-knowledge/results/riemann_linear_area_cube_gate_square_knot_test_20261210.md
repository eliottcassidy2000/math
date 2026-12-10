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


## Eliminate even the rational normalization by a dyadic comparison

Following the seminar's ternary filter for the square-gate quadratic area, the linear cube-gate area has a particularly short dyadic comparator:
\[
T(N)=A_1(4N)-6A_1(2N)+8A_1(N).
\]
Either one-sided \(O_\epsilon(N^{1/2+\epsilon})\) envelope on \(T(m^2)\) is equivalent to RH. The filter is \((\mathcal D_2-4)(\mathcal D_2-2)\), where \(\mathcal D_2D(X)=D(2X)\), so the two main terms vanish exactly. Its inverse on functions growing strictly more slowly than \(X\) is positive:
\[
D(X)=\frac18\sum_{i,j\ge0}4^{-i}2^{-j}T(2^{i+j}X).
\]
Indeed invert each factor by a forward geometric series. In this application \(D=O(X)\), so for the \(2-\mathcal D_2\) factor that estimate alone does not suffice. The needed decay follows already **unconditionally** from the identity with \(E\): its first integrated centered error is
\[
D(X)=-\sum_{d\ \mathrm{odd}}\frac{\mu(d)}{d^2}\,d^3
               \int_0^{X/d^3}(\{u\}-1/2)\,du=O(X^{2/3}).
\]
Below \(X^{1/3}\) the periodic primitive is bounded, giving \(O(\sum d)=O(X^{2/3})\); above it use \(O(X/d^3)\), giving \(O(X\sum d^{-2})=O(X^{2/3})\). Thus both inverses converge and there is no missing linear mode. Also \(D'\) is bounded, hence \(T'\) is bounded wherever defined. Transferring a one-sided bound from squares to real \(X\) costs \(O(\sqrt X)\), so the dyadic iterates in the inverse need not themselves be squares. The positive inverse preserves the chosen side and proves the equivalence.

The rational kernel in this comparator changes sign exactly once: it is \(-3n\) for \(n\le N\), \(5n-8N\) for \(N<n\le2N\), and \(4N-n\) for \(2N<n\le4N\). Thus it compares two positive rational sums separated at \(8N/5\), with no evaluation of either \(\pi\) or \(\zeta(5)\). The algebraic main terms are gone, while the one-sided error criterion remains.


## Fourth-power knots suffice, and squares retain both genuine signs

There is a stronger block-oscillation bound than the pointwise bound on \(D'\):
\[
|D(X+h)-D(X)|\ll h^{2/3}\quad (h\ge1),
\]
uniformly in the starting address \(X\). Indeed an interval integral of \(\{x/d^3\}-1/2\) is bounded by \(O(\min(h,d^3))\), by periodicity and bounded primitive. Multiply by \(d^{-2}\) and split at \(h^{1/3}\), obtaining \(O(\sum_{d\le h^{1/3}}d+h\sum_{d>h^{1/3}}d^{-2})=O(h^{2/3})\). The same modulus holds for the three-term comparator \(T\), since its dilations are fixed. It follows that **fourth powers \(N=m^4\) suffice**: their spacing is \(O(N^{3/4})\), and moving between them costs only \(O(N^{1/2})\), preserving the one-sided envelope. More generally any knot gaps \(O(N^{3/4})\) suffice.

For clarity, removing the envelope altogether does not leave an eventually true sign in either direction. Both \(D\) and \(T\) are unconditionally \(\Omega_\pm(X^{1/2})\), and this survives at square knots. To see this for \(D\), its large-\(X\) Mellin integral \(\int_1^\infty D(X)X^{-z-1}\,dX\) is \(H(z-1)/(z(z-1))\) with the two main-term poles subtracted, initially by calculating the integral of each \((X-n)_+\). For \(T\) the nonreal principal parts are multiplied by \((2^z-4)(2^z-2)\), which is nonzero at the relevant poles. A nontrivial zeta zero \(\rho\) gives a genuine pole at \(z=(\rho+1)/3\); the numerator \(\zeta(z-1)\) has no zeros there. The transform is regular at real points in \([1/2,2/3]\), including the point \(z=2/3\) where the reciprocal zeta factor has a zero. Apply the [nonnegative-transform oscillation argument](prime_wheel_mobius_sparse_edge_signed_oscillation_20261210.md), with the Mellin integral at infinity instead of zero. If a pole lies to the right of \(1/2\), either finite one-sided \(C X^{1/2}\) envelope is impossible. Otherwise a pole on \(1/2\) already forces a nonzero two-sided lower amplitude (or unbounded scaled oscillation at a multiple pole). In either case, at square knots the uniform displacement cost is \(O(N^{1/3})=o(N^{1/2})\), so both signs and their order survive. Fourth-power knots suffice for the RH envelope, but this argument does not transfer a residue-sized lower bound there.
