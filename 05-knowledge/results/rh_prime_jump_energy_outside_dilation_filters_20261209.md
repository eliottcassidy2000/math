# Prime jump energy: a nonlinear test on the 24p/25 rail

Let \(E(x)=\theta(x)-x\), \(m_p=\theta(p)-p-\tfrac12\log p\), and
\[
Q(X)=\sum_{p\le X}(\log p)m_p^2.
\]
For any fixed \(a>0\), the following are equivalent: ordinary RH; \(Q(X)=O(X^2)\); and \(Q(ap)\le 0.90(ap)^2\) for all sufficiently large primes \(p\). In fact on RH the full line eventually satisfies \(0.40X^2<Q(X)<0.90X^2\). This is a nonlinear prime-only test, outside the dilation-filter class. The forward claim uses [the independently checked Lean proof of ordinary RH](https://math.mit.edu/~drew/shortgrh/); this is not a new independent proof of RH.

## Exact correction, and a converse with no short-gap bound

Between prime jumps, \(E'=-1\). At a jump of size \(\ell=\log p\) centered at \(m_p\), the exact change of \(E^3/3\) is \(\ell m_p^2+\ell^3/12\). Therefore
\[
\int_1^X E(t)^2\,dt
=Q(X)+\tfrac1{12}\sum_{p\le X}(\log p)^3
+\tfrac{E(1)^3-E(X)^3}{3}.
\]
The half-jump centering and \(1/12\) are exact. The correction sum is \(O(X\log^2X)\).

A bound on \(Q\) at \(ap\) gives \(Q(X)=O(X^2)\) everywhere by monotonicity and Bertrand's postulate. To pay the boundary when \(E(X)=-D<0\), note that \(D=o(X)\) and \(\theta(2X)-\theta(X)\gg X\) by PNT. If \(D\ge2\log(2X)\), collect subsequent primes up to the first time their log mass reaches \(D/4\). Each such prime has \(m_p\le-D+D/4+\frac12\log(2X)\le-D/2\), since before its jump the accumulated mass was below \(D/4\). Therefore \(Q(2X)\ge D^3/16\). If \(D<2\log(2X)\) its cube is harmless. We get \(\int_1^X E(t)^2dt=O(X^2)\).

By dyadic Cauchy–Schwarz the Mellin integral of \(E\) against \(x^{-s-1}\) is analytic for \(\Re s>1/2\). For \(\Re s>1\), multiplying that integral by \(s\) gives \(\sum_p(\log p)p^{-s}-s/(s-1)\). The higher prime-power terms are analytic in \(\Re s>1/2\), so \(-\zeta'/\zeta\) has no pole there except at 1, proving the converse by the functional equation.

## Forward bound with the correctly scaled square contribution

On RH write \(F=\psi-x,\ R=\psi-\theta\). PNT and elementary higher-power bounds give \(R(x)=\sqrt{x}+o(\sqrt{x})\). [Brent–Platt–Trudgian, Theorem 1](https://maths-people.anu.edu.au/~brent/pd/rpb274-final.pdf#page=2) bound the limsup of \(X^{-2}\int_X^{2X}F(t)^2\,dt\) by \(0.8603\); summing dyadic intervals gives \(0.8603/3\) for the integral from 1 to \(X\). Pointwise RH bounds give \(E(X)^3=o(X^2)\). Cauchy–Schwarz allows \(R\) to be replaced by \(\sqrt{x}\) in the mixed integral at cost \(o(X^2)\); \(\int_1^X R(t)^2dt\sim X^2/2\).

In the mixed term, integrate by parts in the integrated explicit formula \(\int_1^X F(t)dt=-\sum_\rho X^{\rho+1}/[\rho(\rho+1)]+O(X)\). Absolute convergence justifies integration on compact intervals and gives
\[
\int_1^X\sqrt t\,F(t)\,dt
=-\sum_\rho \frac{X^{\rho+3/2}}{\rho(\rho+3/2)}+O(X^{3/2}).
\]
Consequently the absolute normalized mixed term before its factor 2 has limsup at most \(C_0=\sum_\rho|\rho|^{-2}=2+\gamma_E-\log(4\pi)\), using \(|\rho+3/2|\ge|\rho|\) on RH. Expand \(E^2=(F-R)^2\), then use the jump identity:
\[
0.4076 < 0.5-2C_0\le\liminf Q(X)/X^2
\le\limsup Q(X)/X^2\le 0.5+0.8603/3+2C_0 <0.87915 .
\]
This is an explicit constant in an eventual bound, not an explicit numerical cutoff.

The two scales to keep separate are the exact local jump correction \((\log p)^3/12\) and the square-prime reference energy \(X^2/2\) with its mixed term. The [old signed ramp at \(24p/25\)](https://github.com/eliottcassidy2000/math/blob/f0aa4e4a72b7e08ea7e95408a9f71fbdb1894887/05-knowledge/results/rh_24p25_weighted_prime_knots_archive_20261209.md) already has eventual positivity with prime-square weight \(-4\) from verified RH. This new test gives a different equivalent prime-side inequality on that same rail, without a fixed linear dilation or a prime-gap power estimate.
