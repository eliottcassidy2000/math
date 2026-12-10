# An exact one-sided RH test at the anchored zeta wheel edge

The [universal anchored wheel](anchored_metric_wheel_mellin_all_dirichlet_conductors_20261210.md) has a zeta channel with base kernel \(K(t)=1/(e^t+1)\). Removing the smooth sieve factors and the first Euler layer gives the elementary real current
\[
 Q(t)=\sum_{n\ge1}\frac{\mu(n)}{n^2(e^{n^2t}+1)},\qquad
 Q(0)=\frac1{2\zeta(2)}.
\]
For **either** fixed choice of sign, RH is equivalent to the one-sided envelope
\[
  \pm\big(Q(t)-Q(0)\big)\ \le C_\epsilon t^{3/4-\epsilon}
  \quad(t\downarrow0),\qquad\text{for every }\epsilon>0.
\]
Unconditionally, \(Q(t)-Q(0)=O(t^{1/2})\) and is \(\Omega_\pm(t^{3/4})\). Thus asking for eventual positivity instead of an envelope would be false. This is a smooth Möbius criterion in the tradition of the [Riesz and Hardy–Littlewood criteria](https://api.pageplace.de/preview/DT0400.9781108195430_A31720577/preview-9781108195430_A31720577.pdf), with a direct square-dilation kernel selected by the wheel; it is not a proof of RH.

## From the anchored wheel to a clean square layer

In the \(q=2\) anchor, take the sieve over \(p\ge7\) (omit 3 and 5, as well as 2). The finite exclusions leave the geometry and the base kernel unchanged. The infinite wheel has multiplier \(\prod_{p\ge7}(1+p^{-s}/(p-2))\). Apply the dilation filter with coefficients \(\mu(n)/n\) to divide its Mellin transform by \(\zeta(s+1)\); the remaining multiplier is
\[
 \frac{E_\zeta(s)}{\zeta(2s+2)},\qquad
 E_\zeta(s)=
 \prod_{p=2,3,5}(1+p^{-s-1})^{-1}
 \prod_{p\ge7}\frac{1+p^{-s}/(p-2)}{1+p^{-s-1}}.
\]
Its Euler correction converges locally normally for \(\Re s>-1\) and is nonzero on \(\Re s\ge-3/4\): \(p^{3/4}<p-2\) for \(p\ge7\). The same sign-envelope equivalence and unconditional oscillation stated for \(Q\) therefore apply to the centered wheel after just the Möbius filter, with \(Q(0)\) multiplied by \(E_\zeta(0)\). The omitted small primes ensure an artificial Euler zero cannot cancel a zeta pole in the test strip.

If one removes \(E_\zeta\) as well, the residual multiplier \(1/\zeta(2s+2)\) is supported exactly on square dilations, giving \(Q\). This last removal is a legitimate arithmetic dilation filter at every \(t>0\): the reciprocal correction has Dirichlet coefficients with weighted absolute sum \(\sum |e^{-1}(n)|n^{3/4}<\infty\). At \(p\ge7\) this follows by expanding the ratio in a geometric series using \(p^{3/4}/(p-2)<1\), with the first coefficient \(O(p^{-2})\); the three excluded primes contribute finite polynomials. In particular it suffices to work entirely with the explicit series \(Q\), without computing a large wheel.

## Mellin test and its one-sided converse

Absolute convergence at \(t=0\) gives the constant. Also
\[
 |K(n^2t)-1/2|\ll\min(n^2t,1)
\]
immediately gives the unconditional \(O(t^{1/2})\) upon splitting at \(n=t^{-1/2}\). For \(\Re s>0\) the actual Mellin integral of \(Q\) is
\[
 M(s)=\Gamma(s)\frac{(1-2^{1-s})\zeta(s)}{\zeta(2s+2)}.
\]
Subtracting \(Q(0)\) on \(0<t\le1\) reveals the holomorphic centered integral to the right of \(-1/2\), with the displayed continuation minus \(Q(0)/s\). The residue \(Q(0)\) at zero follows either from this bound or from \(\eta(0)=1/2\).

Each zeta zero \(\rho\) with \(\Re\rho\ge1/2\) gives an uncanceled pole at \(s=\rho/2-1\), since \(\Gamma(s)\), \(1-2^{1-s}\), and \(\zeta(s)\) have no zeros in \(-3/4\le\Re s<-1/2\). The assertion for the numerator follows from the [zeta functional equation](https://dlmf.nist.gov/25.4). There are no real poles in \([-3/4,0)\): for \(u>1\) zeta is positive, on \(0<u<1\) the alternating eta sum is positive and \(1-2^{1-u}<0\), and at \(u=1\) the reciprocal zeta has a zero, not a pole.

If an off-line zero existed, choose \(\epsilon>0\) with its translated pole strictly to the right of \(-3/4+\epsilon\). A one-sided envelope would make \(C_\epsilon t^{3/4-\epsilon}\mp(Q(t)-Q(0))\) nonnegative near zero. Its Mellin transform has the same nonreal pole and no real singularity before the real pole of the envelope. This contradicts the real-abscissa theorem for a nonnegative transform (or the positive Taylor-series proof in the [filtered mod-five wheel note](prime_wheel_sparse_edge_half_power_and_two_sided_oscillation_20261210.md)). Conversely on RH, move the Mellin contour to \(-3/4+\epsilon\); only the constant residue is crossed. On this line the reciprocal zeta factor has polynomial growth at a fixed distance from the critical line (use a zero-free disk and Borel–Carathéodory on its logarithm), while [Gamma decays exponentially](https://dlmf.nist.gov/5.11). This gives the two-sided bound, hence either chosen envelope.

The same positivity argument gives the unconditional two-sided oscillation. Pick a nonreal zero of zeta with \(\Re\rho\ge1/2\), guaranteed by zero counting and the functional equation. If its pole is to the right of \(-3/4\), eventual domination on either side by an arbitrarily small multiple of \(t^{3/4}\) is impossible by the real-abscissa argument. If it is on the boundary, multiplying the positive-transform inequality along \(s=\rho/2-1+\delta\) by \(\delta\) bounds the nonzero residue magnitude by the envelope coefficient; choosing the coefficient too small contradicts it. Higher pole order only strengthens the contradiction. The same proof applies with the holomorphic nonzero \(E_\zeta\) left in place.
