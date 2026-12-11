# Uniform local Pollock witness banks at prescribed centers and defects

This extends [the off-resonance chart](cauchy_pollock_off_resonance_prime_height_bank_20261211.md) and [the unimodular annulus](lagrange_pollock_unimodular_annulus_bank_20261211.md) in a different direction: uniform supply in every prescribed subwindow of *both* absolute coordinates, without a global pigeonhole. The chart parameters occupy a thin curved band, not an independently narrowed rectangle, so localizing the center costs one exponent, not two.

Fix positive \(\delta\), nonnegative \(\nu\), and positive \(\kappa\) satisfying
\[
 \kappa\le2\delta+\nu,\qquad \kappa<1/3-2\delta,\qquad
 5\delta+3\nu/2<1/3,\qquad 7\delta+\nu<1/3.
\]
For all sufficiently large \(Y\), uniformly for each prescribed \(m_*/Y\in[1.55,1.65]\) and \(D_*/Y^{2/3}\in[0.63,0.77]\), the bank contains at least
\[
 Y^{\,4/3+2\delta-\kappa-\nu-o(1)}
\]
distinct actual targets \(5T(m)+mD/2\) within
\[
 |m-m_*|\ll Y^{1-\kappa},\qquad |D-D_*|\ll Y^{2/3-\nu}.
\]
Every target counted has five distinct positive indices, primitive offsets, and index diameter \(O(Y^{2/3+\delta/2})\). Constants can depend on the fixed exponents but not the prescribed location. The fixed CRT chart is retained. This does not hit each individual target.

Example: \((\delta,\kappa,\nu)=(1/32,1/8,1/16)\) gives exponent \(29/24-o(1)\) in every such window with widths \(O(Y^{7/8})\) and \(O(Y^{29/48})\). Also \(\nu=0,\ \kappa=2\delta,\ \delta<1/21\) gives the full local exponent \(4/3-o(1)\) even in center windows as narrow as \(Y^{19/21+\epsilon}\).

## 1. Calibrate the curved band from the target

Use the same \(X=Y^{1/3+\delta}, J=Y^{3\delta}\), same fixed congruences, and line
\[
 m(a,q,h;D)=\frac{B(a,h,q)-aD}{h},\quad
 B=(q^3-q)/3+a(40a^2+25aq+5q^2)-ah.
\]
For each allowed prime \(h\asymp J\), take \(a\) in a fixed small window about \(0.10X\). Solve the real strictly monotone equation \(m(a,q_*,h;D_*)=m_*\) for \(q_*=q_*(a,h)\asymp X\). With \(h/J\) in a small fixed interval near 1.05 and the chosen range of \(m_*/Y\), these roots stay in one compact positive interval about \(q/X=1.22\); this follows directly from the strictly increasing leading cubic and its value approximately 1.61 at the nominal constants. On that compact band both \(\partial_q B\) and \(\partial_a B-D_*\) are bounded above and below by positive constants times \(X^2\). In particular \(q_*(a,h)\) has negative derivative bounded away from zero and infinity.

Take \(q\) in a window of length \(U\asymp XY^{-\kappa}\) around \(q_*(a,h)\), with a fixed small prefactor. There are \(\asymp XU\) pairs after the fixed CRT; for each fixed \(q\) the candidate \(a\)'s are in an interval of length \(O(U)\). Replacing \(q_*\) by \(q\) changes \(m\) by \(O(X^2U/J)=O(Y^{1-\kappa})\). Varying \(D\) in its full requested width \(Y^{2/3-\nu}\) changes \(m\) by \(O(Y^{1-2\delta-\nu})\), within the same budget. Use sufficiently small fixed constants for the two subwindows if desired.

## 2. Run the same local sieve without losing the localization

For fixed \(h\) and an extra prime \(p\), the unit-norm obstruction has at most six bad \(q\) residues and one bad \(a\) residue per bad \(q\); the common line-parameter divisor condition adds one pair. Thus for \(p\le U\) the loss is
\[
 O\big((X/(Bp)+1)(U/(Bp)+1)\big)
\]
in a fixed progression of modulus \(B\). To see this, first count \(q\) in the whole \(O(X)\) interval, then use the inverse width \(O(U)\) in the \(a\)-slice. Excluding the fixed extra small primes as in the previous charts, the sum has leading part \(O(XU/(B^2 Z))\), with cross and constant terms \(o_B(XU)\). For \(p>U\) each \(q\) has \(O(1)\) such candidate factors of the nonzero bounded-degree eliminant, and also \(O(1)\) such factors of \(q\) itself. Each candidate gives \(O(1)\) values of \(a\) in the inverse interval. This is \(O(X)\). Roots \(h\mid a q\) cost \(o(XU)\), since \(U/J\) grows by a power. Hence a fixed positive proportion remains. Primitivity follows from \(\gcd(a,q)=1\) and the opposite parity of the radii, as in the unimodular chart. Fixed-prime conditions and the line's CRT for \(D\) are unchanged. There are \(XUJ/Y^{o(1)}\) surviving lines.

## 3. Shorten the norm annulus, not the congruence

Use \(H=\sqrt{XY}\), norm modulus \(M\asymp X^2\), and the new norm window \(W=Y^{4/3-\delta-\nu}\), because \(|d(2S)/dD|\asymp X^2/J\). Lagrange's annular proof uses \(\asymp H/\sqrt W\) disjoint unimodular boxes in a fixed positive angular sector. It is uniform in the real center: the only local inputs are radius \(\asymp H\) and thickness \(\asymp W/H\). The smaller coefficient side is \(W^{3/4}/\sqrt H\), which grows by a power under the stated inequalities, and both sides are \(o(M)\). The same completed conic estimates give main \(W/M=Y^{2/3-3\delta-\nu}\), up to subpower factors, and aggregate error \(Y^{1/3+2\delta+\nu/2+o(1)}\). The first strict analytic inequality makes the main dominate. Divide by the subpower sum-of-two-squares multiplicity bound to obtain that many distinct heights per line. Translated indices are positive, since \(H=o(Y)\), and distinct in the selected angular sector, where both radii and their difference dominate \(X\).

## 4. Charge collisions using the thin band

Use Cauchy's monic cubic collision bound unchanged at fixed \((a,h,q,a',h')\): the number of \(q'\) is at most \(d^{o(1)}w(d)\), with \(d=|h'a-ha'|\) for unequal heights and \(d=|a-a'|\) for equal heights. This remains valid when the \(D\)-window is shortened. For each fixed \(a,h\) there are only \(O(U)\) admissible initial \(q\)'s, even without its arithmetic conditions. Thus the earlier average over \(a,a'\) and \(h,h'\) loses exactly this factor \(U/X\), bounding total collisions by \(U X^2 J^2Y^{o(1)}=Y^{1+9\delta-\kappa+o(1)}\). The incidence count exponent is \(4/3+2\delta-\kappa-\nu\); the final strict inequality ensures that subtracting collisions leaves the asserted lower bound. Distinct center bands name distinct integers, as in the original chart.

The useful transfer is the target-calibrated band: solve for a real line parameter, then count actual integer points in a strip whose two one-coordinate slices are both short. The moving center is fixed to the desired window before the conic choices are made; norm completion and collisions never reselect it.
