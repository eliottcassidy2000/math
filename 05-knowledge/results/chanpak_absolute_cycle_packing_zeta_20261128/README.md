# The Farey flip before specializing to two colors

2026-11-28. The fixed Farey six-site flip has an exact cycle-packing difference polynomial. For nonnegative even flank addresses \(x,y\), write \(P_-,P_+\) for the polynomials of its lower and upper Hamiltonian count hosts. Then
\[
P_+(z)-P_-(z)=z\left[1+(z-2)\left(2+\tfrac32(x+y)\right)\right].
\]
Thus the constant +2 at \(z=2\) hides an unbounded change in the cycle-packing count at \(z=1\). The latter recovers the sum line used by the critical-shell decoder. It can be prescribed modulo any fixed odd modulus, **simultaneously** with any compatible height residue modulo 29, with the same \(O(H^{3/4})\) critical-shell exception exponent. We give the exact compatibility test below.

## 1. Replace one count by its counting polynomial

Let \(P_T(z)=\sum_{\mathcal C}z^{|\mathcal C|}\), where \(\mathcal C\) ranges over vertex-disjoint collections of directed odd simple cycles of length at least three; cycles are modulo rotation, not reversal. The empty collection contributes 1. The [Rédei–Berge expansion](https://arxiv.org/html/2307.05569) gives \(P_T(2)=H(T)\). Over a finite field \(\mathbb F_q\), each collection has \(q^{|\mathcal C|}\) decorations by assigning one field element to each cycle. In fact the disjoint union of affine spaces with coordinates indexed by each collection gives a scheme over \(\mathbb Z\) with polynomial point count \(P_T\); this construction depends only on cycle packing and is not an arithmetic model of the tournament itself.

For \(P_T(z)=\sum_j p_jz^j\), its finite-field zeta is \(\prod_j(1-q^jt)^{-p_j}\). The [Soulé polynomial-count limit](https://arxiv.org/abs/math/0304444), in the normalization \(\lim_{q\to1}(q-1)^{P_T(1)}Z_q(q^{-s})\), is \(\prod_j(s-j)^{-p_j}\). The limit follows factor by factor, since \(1-q^{j-s}\sim(s-j)(q-1)\). The order of decay at real \(s\to+\infty\) is \(P_T(1)\). The individual exponents retain the pack sizes and are more informative than that total.

The recent [Long degree-polynomial note](https://github.com/long-mathematics/abelian-degree-polynomials/blob/main/papers/curve_rh_single_scale.tex) isolates the characteristic roots of a polarized endomorphism by bounding its degree polynomial at a single critical scale for each power of the endomorphism. Here the shared principle is to keep the polynomial and identify what a distinguished specialization cannot detect. The two settings differ: \(q^j\) here comes from elementary affine-space factors; there is no polarized square-root spectrum and no input from classical RH. The note concerns finite-field curve RH; [the classical zeta RH is listed as open by Clay](https://www.claymath.org/millennium/riemann-hypothesis/). This is a counting-polynomial companion to the repo's [marked finite-zeta readouts](../finite_zeta_and_moore_pentagon_boards_20261128), not an identification with finite multiple zeta values.

## 2. Compute the full flip, without fitting heights

Use the [Farey core and apex](../chanpak_literal_square_shells_20261128): the six ordinary vertices \(D\), outgoing rows \((16,5,9,19,38,15)\) in the upper host, apex outgoing mask 35 on \(D\), and flip \((1,4)\) for the lower host. The ordered flanks and their tags are as in the original construction. For \(S\subseteq D\), write \(H(S)\) for its path count, with \(H(\varnothing)=1\). Define
\[
U(z)=\sum_{\varnothing\ne S\subseteq D}H_{\rm end\,untagged}(S) P_{D-S}(z),\quad
V(z)=\sum_{\varnothing\ne S\subseteq D}H_{\rm start\,tagged}(S) P_{D-S}(z),\quad
W(z)=\sum_{S\subseteq D}H(S) P_{D-S}(z).
\]

Any cycle not using the apex stays in \(D\). If the unique apex cycle uses neither flank, count it together with the no-apex case by \(P_{D+\mathrm{apex}}\). A cycle in one flank with no \(D\) sites has \(f(x)/2\) or \(f(y)/2\) options: the ordered one-flank chart has count \(1+f\) and cannot pack two cycles. For a cycle using the left flank and a nonempty subset of \(D\), but no right flank, the number of eligible left subsets is \(x\), selected by a tagged first site and any later subset. Exactly half have each parity, because a tagged first site is never the last site (the address is even), so toggling the last site pairs the two parities without changing eligibility. Choose the parity to make the total cycle length odd. The \(D\)-path must end untagged, giving \(xU(z)/2\). On the right the dual first-site toggle gives \(yV(z)/2\). For both flanks the \(D\)-path can be empty and has no endpoint guards; half of the \(xy\) choices have the required combined parity. Each apex cycle adds one factor \(z\). Hence the exact polynomial is
\[
P_T=P_{D+\mathrm{apex}}+
 \frac z2\big((f(x)+f(y))P_D+xU+yV+xyW\big).
\]

Enumeration on 6 and 7 sites gives:

| Polynomial | Lower host | Upper host |
|---|---|---|
| \(P_D\) | \(1+12z+z^2\) | same |
| \(P_{D+\mathrm{apex}}\) | \(1+45z+5z^2\) | \(1+42z+7z^2\) |
| \(U\) | \(93+18z\) | \(87+21z\) |
| \(V\) | \(100+31z\) | \(94+34z\) |
| \(W\) | \(188+64z+z^2\) | same |

The replay counts odd cycles by choosing their subset, rooting at its least vertex and counting directed closing paths. For the pack recursion, the least available vertex is either unused or belongs to exactly one of the chosen odd cycles. This verifies the table independently of the original scalar profiles. Subtraction proves the claimed polynomial. The reversal in signs is structural: the upper Hamiltonian-count host loses \(3+3(x+y)\) single cycles and gains \(2+\tfrac32(x+y)\) two-cycle packings, with three-cycle packings unchanged. Among positive real evaluation weights, \(z=2\) is the only one where the flip stays bounded as \(x+y\) grows.

With \(m=(x+y)/2\), the absolute zeta ratio (upper/lower) is
\[
\frac{(s-1)^{3+6m}}{(s-2)^{2+3m}}.
\]
In particular \(P_+(1)-P_-(1)=-1-3m\), and even equal *literal edges* can hide different spectral ratios: \((x,y)=(4,28),(52,2)\) give the same counts \(41757,41759\) but give \(m=16,27\) and absolute-count responses \(-49,-82\). These samples are from the even-address chart, not required to be on the dyadic sublattice used below.

## 3. Joint selection with an exact local obstruction

In the [critical-shell decoder](../chanpak_critical_shell_density_20261128) write \(x=2a,y=2b,m=a+b\). For odd \(m\) the parity terms combine to a constant; eliminating the nonlinear correction modulo 29 gives
\[
L\equiv m^2+m+28-(2a-m+2)^2\pmod{29}.
\]
Therefore a fixed sum class \(m\bmod29\) admits exactly 15 lower-height residues; the necessary and sufficient condition for a requested \(r\) is that \(m^2+m+28-r\) be a square, zero allowed. Fix an odd modulus \(M\) and prescribe \(m\equiv b_0\bmod M\). If \(29\mid M\) apply the square test at \(m=b_0\). If \(29\nmid M\), any \(r\) is possible: choose \(a\equiv0\) and solve \(24+5m\equiv r\bmod29\), then combine with \(b_0\bmod M\). In either compatible case choose one residue \(a_0\bmod29\) solving the displayed equation.

For the decoder combine the selected \(m\)-class modulo \(M'=\operatorname{lcm}(M,29)\) with \(m\equiv-1\bmod D\), for dyadic \(D\). Replace the sum-line spacing \(D\) in the critical-shell argument by \(M'D\) and round scan endpoints to \(a\equiv a_0\bmod29\). Here the dyadic quotient is **still** \(D\). For \(D\to\infty\), the scan brackets \(N\) by the same proxy argument, using \(W=K X^{1/4}\sqrt{M'D}\) and changing the endpoints by at most 29. A regular 29-step crosses no quotient boundary; the varying-part estimate of the original proof gives \(O_{M'}(W+D)=O_{M'}(W)\). There are \(O(W/D)\) straddles per scan and \(O_{M'}(\sqrt X/D)\) scan lines. The bound \(O_{M'}(\sqrt X/D)\) for an individual straddling jump still holds for \(D\ll X^{1/6}\). Both exceptional-interval exponents are unchanged. In the critical shell take \(D\asymp \kappa X^{1/6}\), with \(\kappa\) small depending on the fixed modulus so the regular bound is less than one quarter of shell width. Counting intersections with the shell shows the asserted \(O_M(H^{3/4})\) bound uniformly over its finitely many compatible residue requests. The same trade-off as before gives \(\Omega_{M,\eta}(H^\eta)\) disjoint pairs with \(O_{M,\eta}(H^{3/4+5\eta})\) exceptions for \(0<\eta<1/20\), by reducing the exponent of \(D\) from \(1/6\) to \(1/6-4\eta/3\).

This fixes the residue of the absolute response \(-1-3m\) through the sum class, rather than merely coloring the scalar count in hindsight. It still does not fix the exact height or give nested Mills persistence. The compatibility obstruction applies to this chart, not to all tournaments.

## Replay

Run node replay.js. It checks the five profile polynomials on each core, expands literal full hosts of small size by the cycle-set recurrence, verifies the equal-height collision, and exhausts the \(29^2\) residue pairs against the quadratic square test. It also uses BigInt shell comparisons for simultaneous modulus constraints, including an incompatible request on the 29 chart. Finite tests do not enter the asymptotic proof.
