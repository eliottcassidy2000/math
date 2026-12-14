# Exact all-degree defect for the four distinct physical apex forms

On the depth-two Gilbreath fan, identify repeated occurrences of each of the four distinct apex formulas and keep the apex as the only marked output. Let \(P\) be the resulting six-pair compatible algebra and \(B\) the simultaneous divided-Frobenius algebra. The two are equal over \(\mathbf Q\) and differ by one bit in transverse degree two, as in the [physical chamber calculation](./gilbreath_physical_depth_two_chamber_tuple_gluing_20261214.md). The entire integral difference, including all higher degrees, is
\[
 P/B\ \cong\ \big(\mathbf F_2[y,s]/(s^2)\big)[-2],
 \qquad s=x-y,\quad t=z-y,\quad t\text{ acts as }-s .
\]
This is a module, not a quotient ring. Its generator is \(4st\) on chart \(11\) and zero elsewhere. That bit survives one transverse multiplication (by \(s\) or \(t\)) and then dies. The central translation coordinate \(y\) is unrestricted.

## Reduce to one corner

Write \(R=\mathbf Z[y,s,t]\) and label the shifted apex values \(0,2s,2t,2(s+t)\) on the four charts. The [four-coordinate presentation and exact triple result](./frobenius_actual_depth_two_chambers_mixed_order_two_20261214.md) show that the triple omitting \(00\) glues exactly. Exchanging \(W\) with \(-W\) preserves its generated algebra and permutes \(00\leftrightarrow11,\ 10\leftrightarrow01\); it preserves the compatibility relations too. Hence the triple omitting \(11\) glues exactly. Subtract a generated section agreeing on that triple. Every obstruction is therefore represented on chart \(11\) alone.

Its value must lie in
\[
 K=(2s,s^2)\cap(2t,t^2)\cap(2(s+t),s^2+t^2,s^2t^2).
\]
First intersect the axis ideals to get \(st(2,st)\), by monomial comparison. Put \(h=s+t\). The third ideal in \(R=\mathbf Z[y,s,h]\) is \((2h,h^2+2s^2,s^4)\): the cross terms vanish modulo \(2h\), and substituting \(h^2=-2s^2\) converts the quartic to \(-s^4\). This ring, as a module over \(\mathbf Z[y,s]\), has basis summands \(1\) modulo \((4s^2,s^4)\) and \(h\) modulo \(2\). To check this, first reduce by the monic \(h^2+2s^2\), then impose \(2h=0\) and its product with \(h\), and impose \(s^4=0\). In it \(2st=-2s^2\), whose annihilator is \((2,h,s^2)\). Hence
\[
 K=(4st,\ 2st(s+t),\ s^2t^2);
\]
the apparent extra generator \(2s^3t\) equals \(2s^2t(s+t)-2s^2t^2\).

## Compute the supported part of the generated algebra

Use the four simultaneous coefficient generators from the cited presentation:
\[
 g_1=2s e_s+2t e_t,\quad
 g_2=s^2e_s+t^2e_t+4st e_se_t,\quad
 g_3=2st(s+t)e_se_t,\quad
 g_4=s^2t^2e_se_t.
\]
Here \(e_s,e_t\) are branch indicators in the ambient split ring. The generated supported ideal contains \(8st\) by \(4g_2-g_1^2\), and contains the other two generators of \(K\) by \(g_3,g_4\). The remaining quotient is thus cyclic, killed by \(2,h,s^2\). To prove no further relation, only transverse degrees two and three need checking over \(\mathbf Z[y]\).

In degree two, a section supported at \(11\) has value in \(8st\mathbf Z[y]\), as the original order-two witness calculation shows. In degree three use \(g_1^2\equiv4g_2\) modulo supported multiples of \(8st\), and \(g_1^3\equiv4g_1g_2\) modulo the same ideal. Apart from \(g_3\), every remaining expression is \(P_2g_1+P_1g_2+\theta g_1g_2\) with \(P_j\) transverse homogeneous of degree \(j\) and \(\theta\in\mathbf Z[y]\). Vanishing on charts \(10,01\) gives
\[
 2P_2+sP_1+2\theta s^2=2P_2+tP_1+2\theta t^2=0.
\]
Subtract and cancel \(s-t\); this gives \(P_1=-2\theta(s+t)\), \(P_2=\theta st\). At \(11\) the last two terms cancel and the remaining value is \(\theta\, 2st(s+t)\). Therefore every supported cubic is in \((8st,2st(s+t))\); \(4s^2t\) is not, since after canceling \(st\) and comparing the two linear coefficients, a multiple of \(2(s+t)\) that vanishes at the \(t\)-coefficient mod 8 also vanishes at the \(s\)-coefficient mod 8. This proves the exact annihilator and the graded description.

This completes the integral calculation for the **equal-form, apex-only** quotient, not the eight-chart algebra with inner outputs and quadrant tents. In the [all-degree tent repair](./weil_gilbreath_physical_octagon_three_tent_integral_all_degree_repair_20261214.md) the retained marks are different. Here the equal-form bit has exactly one descendant. This resembles the atlas's finite-difference staircase in making the transition on the obstruction matter, but the transition here is the square-zero transverse coordinate rather than a prime-power jump in degree. The separate bad-prime budget calculation and two-weight collision both motivate keeping the actual annihilator rather than cataloguing degrees independently. No statement about prime-gap heights follows.
