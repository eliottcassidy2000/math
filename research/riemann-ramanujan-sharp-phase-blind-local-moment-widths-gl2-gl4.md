# Sharp phase-blind local Satake tests: one, two, six

For a rank-\(n\) unramified unitary Satake packet, keep the magnitudes \(|p_k|\) of the power traces \(p_k=\sum_i\alpha_i^k\), but not their complex phases. Multiplying by a common unit scalar makes the determinant 1 and changes none of these measurements. Assume reciprocal-conjugate symmetry \(\alpha\mapsto1/\overline\alpha\) with multiplicity.

**Result:** the sharp consecutive widths for the temperedness decision in ranks 2, 3 and 4 are **1, 2 and 6**. Rank four really needs six: two explicit packets agree in all five earlier magnitudes, but only one is tempered. This is a local finite test, not a bound on actual global cuspidal parameters. Compare the much smaller [complex half-trace tests](https://github.com/eliottcassidy2000/abstract-structures/blob/main/tracks/riemann-gl-n-ramanujan-first-tests-20261212.md) and the [rank-two and rank-three sparse exact readings](../05-knowledge/results/riemann_ramanujan_low_rank_sparse_trace_exact_classification_20261212.md).

## Ranks two and three

At determinant 1 the rank-two trace is real; the test is \(|p_1|\le2\). In rank three, write \(s=p_1\). The polynomial is \(z^3-sz^2+\bar s z-1\) and \(p_2=s^2-2\bar s\). The cubic discriminant is the real quantity
\[
2|p_2|^2-|p_1|^4+10|p_1|^2-27 .
\]
It is nonpositive for three unit-circle roots, since their squared pairwise differences have common total phase and sign \((-1)^3\). In the nonunit case the roots have the form \(R e^{i\theta},R^{-1}e^{i\theta},e^{-2i\theta}\); the product of the three unsquared differences is real and nonzero, proportional to \((R-R^{-1})(2\cos 3\theta-R-R^{-1})\). Thus the discriminant is strictly positive. A single magnitude is insufficient: traces \(+17/16,-17/16\) give real reciprocal cubics with a root 1 and residual quadratic parameter \(s-1\); only the first is unit-circle. The larger root of the second packet is below \(\sqrt2\).

## Rank-four elimination

Write the polynomial as \(z^4-sz^3+tz^2-\bar s z+1\), \(t\in\mathbb R\), and set
\[
u=|s|^2,\quad x=\Re(s^2),\quad \eta=t^2,\quad v=t^2-tx,\quad B_k=|p_k|^2 .
\]
The transformations of common rotation by \(i\) and conjugation preserve radial status. With \(\eta>0\) we can therefore take \(t=\sqrt\eta\), and \(u,x\) determine \(s\) up to conjugation and sign. If \(u=0\), \(B_2\) already determines \(|t|\), so assume \(u>0\). The first two reads determine \(u\) and \(v=(B_2-u^2)/4\). Write \(d=4u-4\). For \(\eta>0\), Newton's recurrences give
\[
\begin{aligned}
B_3&=u^3-6u^2+9u+(6u-6)v+(3u-6)\eta+12v^2/\eta,\\
B_4&=u^4+8u^2v+d^2-2du^2+8v^2+4u^2\eta-4\eta^2+4d v^2/\eta.
\end{aligned}
\]
In particular, if two positive \(\eta\)'s give the same first four reads, subtracting these identities gives \(\eta_1+\eta_2=3u-2\), and \(12v^2=(3u-6)\eta_1\eta_2\). The same relations apply if just one \(\eta\) is zero: now \(v=0\), and directly \(B_3\) at \(t=0\) is \(u^3-6u^2+9u+12x^2\). Matching it gives \(x^2=(u-2)\eta_{\rm other}/4\), and matching \(B_4\) gives \(\eta_{\rm other}=3u-2\). If both are zero, \(B_3\) determines \(x^2\), enough up to rotation.

On every such unequal pair the following two exact differences hold:
\[
\frac{\Delta B_5}{\Delta\eta}=-15(u-2)-10v,\qquad
\left.\frac{\Delta B_6}{\Delta\eta}\right|_{\Delta B_5=0,\ u>2}
=-6(u-2)(u-3).
\]
For an algebraic audit, put \(S=3u-2\), \(L=(6-u)/4\), and \(F=(u-2)S/4-2v\). In both charts \(x^2=L\eta+F\), including the \(t=0\) limit just described, and \(tx=\eta-v\). With \(w=s^2\), Newton gives
\[
p_5/s=w^2-5tw+5\eta+5u-5-5t\overline w/u .
\]
Set \(h=1-1/u\), \(R=2x^2-u^2-5t(1+1/u)x+5\eta+5u-5\). Then \(B_5=u[R^2+(u^2-x^2)(2x-5ht)^2]\). Substitution makes this a quadratic in \(\eta\); taking its difference at fixed sum \(S\) gives the first identity. With \(J=x^2,C=tx\), set
\[
 U=4J-3u^2+9\eta+6u-3,\quad V=-12J+6u^2-2\eta-12u+6,\quad
 W=4J-u^2-12C+9\eta+6u-9 .
\]
Then \(B_6=(CU+\eta V)^2/\eta+(u^2-J)W^2\). After \(v=-3(u-2)/2\), reduce using \(\eta^2=S\eta-9(u-2)\) and \(1/\eta=(S-\eta)/(9(u-2))\). The coefficient of \(\eta\) is the second displayed identity. The [replay](https://github.com/eliottcassidy2000/math/blob/fec2cd90059d149e1da31d2817085754e84c2701/04-computation/ramanujan_gl4_phase_blind_six_moment_sharp.js) checks both reductions as symbolic integer polynomials, not sample agreement.

These identities leave only two possible unequal-\(\eta\) cases after six reads:

* \(u=2,v=0\): then \(x=t\) after rotation, with the zero case \(x=t=0\) included. Write \(s=\sqrt2e^{i\theta}\). The four explicit unit nodes \(e^{i\theta\pm i\pi/4},\, i e^{-i\theta},\,-i e^{-i\theta}\) have the required \(s\), determinant 1 and \(t=2\cos2\theta=x\).
* \(u=3,v=-3/2\): the two \(t\)'s are \((\sqrt{13}\pm1)/2\), with \(x=t+3/(2t)\). Both quartics have all roots on the circle. The rational Cayley sign certificates are in the replay: the smaller \(t\) has a root at \(z=1\) and three other real Cayley roots, and the larger has four disjoint change-of-sign intervals.

For \(u<2\) the product condition cannot hold for two positive \(\eta\)'s, and the zero/nonzero case requires \(u\ge2\). There are therefore no remaining opposite radial answers after six reads.

## Five-read collision and finite certification

Choose
\[
\eta_1=41/20,\quad \eta_2=117/19,\quad
u=1293/380,\quad v=-3(u-2)/2,\quad
t_i=\sqrt{\eta_i},\quad x_i=t_i-v/t_i .
\]
The sum and product conditions hold and the fifth-read difference vanishes. Recover \(s=A+iB\) from \(A=\sqrt{(u+x)/2}\), \(B=\sqrt{(u-x)/2}\). Under \(z=(1+iy)/(1-iy)\), the real quartic has coefficients
\[
(2-2A+t,\ 4B,\ -12+2t,\ 4B,\ 2+2A+t)
\]
in ascending order. The smaller \(\eta\) has discriminant between \(-2515\) and \(-2514\), giving two real Cayley roots. The larger one gives four real roots by signs at \(-1,-3/4,-1/4,1/2,3/5,7/10\), namely \(+,-,+,+,-,+\). The [integer outward-interval check](https://github.com/eliottcassidy2000/math/blob/fec2cd90059d149e1da31d2817085754e84c2701/04-computation/ramanujan_gl4_phase_blind_six_moment_sharp.js) proves these sign claims. The omitted Cayley point \(z=-1\) is not a root here. Both packets are realizable as spherical unitary local data: the off-circle pair has common unitary phase and radius \(<\sqrt {17}\) by the elementary Cauchy bound, so one can use a complementary pair over residue field of size 17 and the other unitary characters, as in the [local spherical construction](https://github.com/eliottcassidy2000/math/commit/dab6f48cf6072b9f8e5c5cc6ebeb8bfead1298cd). A formal collision between unitary local packets is not an automorphic counterexample.

Archive moves: the [local Gram track](https://github.com/eliottcassidy2000/abstract-structures/blob/main/tracks/ramanujan-local-gram.md) distinguishes entrywise magnitudes from a sign test; [spectral registration distances](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/tied-registration-distance-and-affine-short-bank.md) distinguish a clean read from its lost axes; [marked skew returns](https://github.com/eliottcassidy2000/abstract-structures/commit/82cc3398782e2f7d4bc892e1159fefc34110f088) illustrate separation by the next genuinely independent coefficient.
