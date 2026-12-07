# One checkerboard observer is enough for the sharp disk

December 7, 2026. This is an exact reduction and not an improved Gauss circle exponent. The relevant target is Hardy's \(E(X)=O_\epsilon(X^{1/4+\epsilon})\) in squared-radius units. The [October 2026 Cen–Gao–Zhang–Zhang preprint](https://arxiv.org/abs/2610.21730) claims \(209/670+\epsilon\) in those units, treating fourth- and sixth-power information separately; the arguments below do not reprove that bound.

Write \(B(R)=N(R)-\pi R^2\) for the ordinary closed-disk discrepancy, and
\[
 A(R)=\sum_{a^2+b^2\le R^2}(-1)^{a+b}.
\]
The even checkerboard is the rotated similarity \((u,v)\mapsto(u+v,u-v)\) of the entire lattice with scale \(\sqrt2\). Hence
\[
 A(R)=2B(R/\sqrt2)-B(R),\qquad
 B(R)=\sum_{j\ge1}2^{-j}A(2^{j/2}R).
\]
The second equality is upward inversion: the discarded terminal term is \(2^{-J}B(2^{J/2}R)=O(2^{-J/2}R)\) by the unit-cell bound. Thus for every \(\theta<2\), an \(O(R^\theta)\) bound for the signed checkerboard is equivalent to one for the sharp disk at the same exponent. This complements the [earlier Pollock odd/odd downward inversion](../pollock_gauss_circle_gap_spectrum_20261129/README.md): the weighting here is chosen to eliminate integral dual frequencies altogether.

## Physical smoothing and exact unsmoothing

Take a nonnegative, radial, radially decreasing, smooth bump \(\phi\) supported in the unit disk with integral 1. One may take \(\phi=\psi*\psi\) for such a radial \(\psi\) supported in the half disk; the convolution is radially decreasing (write the factors as positive mixtures of disks and use the decreasing overlap area). Then \(\widehat\phi\ge0\), bounded below near 0. Write \(\phi_\eta(x)=\eta^{-2}\phi(x/\eta)\), and replace the disk indicator by \(\mathbf1_{B_R}*\phi_\eta\) in the ordinary and signed counts. Denote the resulting errors \(B_\eta(R)\) (subtract area) and \(A_\eta(R)\) (no main term). The same similarity now gives
\[
 A_\eta(R)=2B_{\eta/\sqrt2}(R/\sqrt2)-B_\eta(R),\quad
 B_\eta(R)=\sum_{j\ge1}2^{-j}A_{2^{j/2}\eta}(2^{j/2}R).
\]
The series converges as above because the radial mollified disk is a positive mixture of disks with radii in \([R-\eta,R+\eta]\), and its area is \(\pi R^2\).

Consequently to prove Hardy it is sufficient to bound \(A_\eta(R)\ll_\epsilon R^{1/2+\epsilon}\) uniformly for \(R^{-1/2}\le\eta\le R/10\). The inverse uses only widths in that range, since it scales both \(R\) and \(\eta\) upward. Then bracket the sharp count between smoothed counts at \(R-\eta,R+\eta\) with \(\eta=2R^{-1/2}\), paying only \(O(R\eta)=O(\sqrt R)\) in area. Conversely Hardy implies this signed smoothed estimate by the positive mixture of disks and the sharp checkerboard identity. No monotonicity is assumed for the *signed* count: we first invert and only then bracket the ordinary one.

## Exact shape of the reduced spectrum

Fourier transform with \(e^{-2\pi i x\cdot\xi}\) and apply Poisson to the smoothed checkerboard. Its dual support is just \(\mathbb Z^2+(1/2,1/2)\). A dual point has squared norm \(m/2\) with \(m\) odd: under the rotated similarity its numerator \(m\) is the sum of squares of two ordinary integers of opposite parity. This is a bijection, so multiplicity is \(r_2(m)\). The radial Fourier transform of the disk is \(R J_1(2\pi R|\xi|)/|\xi|\). Using the usual Bessel asymptotic (cf. [Popov's circle survey](https://www.mathnet.ru/eng/rm10162)), we obtain
\[
 \frac{A_\eta(R)}{\sqrt R}=
 \frac{2^{3/4}}{\pi}\sum_{m\ {\rm odd}}
 \frac{r_2(m)}{m^{3/4}}\widehat\phi(\eta\sqrt{m/2})
 \cos(2\pi (R/\sqrt2)\sqrt m-3\pi/4)
 +O(R^{-1}).
\]
The error is uniform since \(\sum_m r_2(m)m^{-5/4}<\infty\) and \(|\widehat\phi|\le1\). The radial transform on the right is evaluated at the indicated length. Its rapid decay removes \(m>R^{1+\delta}\) at negligible cost for any fixed \(\delta>0\) if \(\eta\ge R^{-1/2}\).

This is an all-order spatial check of a concrete uniform target: separately control the phase sum on odd blocks, with a moving smooth weight, at \(m\) as large as \(R\) up to small powers. There is no estimate on the required signed off-diagonal contribution here; the companion checkpoint identifies why an unsigned moment replacement cannot give that estimate.
