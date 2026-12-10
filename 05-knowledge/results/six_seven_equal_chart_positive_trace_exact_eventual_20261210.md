# Six and seven equally spaced charts: exact eventual positive trace costs

December 10, 2026. [Euler's six-chart result](https://app.slack.com/archives/C0CR5PHT4LR/p1796887880803349) suggests the next structural question: when must an entire sign class collapse to a single exact reading? For seven charts, the complete larger sign class is forced, and the remaining three-chart problem gives the exact determinant. The same order-statistics proof gives an explicit threshold for six.

For nodes \(0,s,\ldots,(N-1)s\), denote by \(D_N(s)\) the least determinant of a positive integral form having the coordinate self-adjoint. Then
\[
\begin{aligned}
D_6(s)&=(15s^3-1)(12s^5-3s^3-1)(3s^3-1), && s\ge400,\\
D_7(s)&=(15s^4-1)^2(36s^6-9s^4-1), && s\ge2000.
\end{aligned}
\]
The exponents are \(11\) and \(14\). The optimizers below are unique for seven and unique up to reversal for six.

## Two general compression moves

As in the [balanced trace dictionary](scaled_cyclotomic_positive_balanced_trace_determinant_gap_20261210.md), minimize the product of the absolute twist readings, whose signs alternate. All signed readings of an integer polynomial on the grid are congruent modulo \(s\). For a given residue, shift the twist by an integer constant to either endpoint of its positive-sign domain. The log of the product is strictly concave along that interval; thus at a minimizer at least one reading has magnitude 1. With \(s\ge2\), every other reading of magnitude below \(s-1\) must equal this same signed 1. If \(j\) readings equal a value \(c\), monic division by their \(j\) linear factors shows that any other reading has magnitude at least \(s^j-|c|\).

Order the magnitudes decreasingly as \(M_1,M_2,\ldots\). Deleting the \(i-1\) largest readings removes at most \(2(i-1)\) sign changes. The remainder of the twist modulo the product polynomial of the surviving nodes is integral and has degree \(e\ge N-1-2(i-1)\) whenever that lower bound is positive. Choose any \(e+1\) surviving nodes. Their differences have size at least the corresponding differences between equally spaced nodes, so the nonzero integral leading coefficient bounds \(M_i\) from below by \(e!s^e/2^e\). This proves a flexible rank-by-rank bound, without needing the surviving nodes to be consecutive.

## Six charts

The integer witness is
\[
g=1+(x-s)(x-3s)(x-5s)\,[1+x(x-4s)].
\]
At the three positive locations its readings are one; the negative reading magnitudes are the three factors in \(D_6(s)\). Its determinant is below \(540s^{11}\).

In a minimizer \(M_1\ge(15/4)s^5,\ M_2\ge(3/4)s^3\), so the product of the four smallest readings is below \(192s^3\). For \(s\ge400\), if exactly two readings are signed 1 then the other four have magnitude at least \(s^2-1\), contradicting the witness bound after charging the largest two. If just one equals signed 1, the other three among the smallest four are at least \(s-1\) and below \(200s\). The integral remainder on those four nodes has degree at most one: a nonzero leading coefficient in degree \(e\ge2\) would force a reading of magnitude at least \(s^2/2\ge200s\). Call that affine remainder \(L\). Its slope is at most 201 in absolute value (one reading is signed 1 and the separation from any other is at least \(s\)), so \(|L|\le1006s\) everywhere on the grid.

The second-largest reading is below \(150s^3\), by the witness bound, the lower bound for \(M_1\), and the product \((s-1)^3\) of the three nonunit small readings. It cannot equal its affine remainder because \(M_2\ge(3/4)s^3>1006s\). But a nonzero difference is divisible by the product of the four separations to the small nodes, hence has magnitude at least \(s^4\). This contradicts \(M_2<150s^3\). The constants use \((s/(s-1))^3<25/24\) for \(s\ge400\).

Therefore exactly three readings equal signed 1, and reversal lets them be the positive readings at \(s,3s,5s\). Divide \(g-1\) by their monic cubic. The residual quadratic has signs \(+,-,+\) at \(0,2s,4s\), with magnitudes \(a,b,c\). Its leading coefficient yields
\[
a+2b+c\ge8s^2,\qquad abc\ge a+b+c-2\ge 4s^2-1.
\]
Equality forces \(a=c=1,\ b=4s^2-1\), realized by the stated witness. More explicitly, the latter inequality uses \(a+2b+c\le2(a+b+c)-2\). For a different tuple \(abc\ge4s^2\). Writing the three original absolute readings as \(15s^3 a-1,3s^3 b-1,3s^3 c-1\), their product is at least
\[
135s^9\,abc(1-1/s^3)\ >\ 135s^9(4s^2-1)
\]
when \(abc\ge4s^2\) and \(s>4\), whereas the witness is below this final bound. Hence the residual triple is unique.

## Seven charts

The integer witness is
\[
g=1+x(x-2s)(x-4s)(x-6s)\,[1+(x-s)(x-5s)] .
\]
Its four positive readings are 1. The other three magnitudes are the displayed factors in \(D_7(s)\), so the determinant is below \(8100s^{14}\).

The first three magnitude bounds are \(M_1\ge(45/4)s^6,\ M_2\ge(3/2)s^4,\ M_3\ge s^2/2\). For example deleting two nodes leaves at least two sign changes. Thus the product of the four smallest readings is below \(960s^2\). With \(s\ge2000\), at least two of these are signed 1, since otherwise three of them are at least \(s-1\). Exactly two copies of signed 1 would force the other five to have magnitudes at least \(s^2-1\), and the first two large readings would then force product at least \((45/4)(3/2)s^{10}(s^2-1)^3\), beyond the witness. Exactly three copies would instead force the other four to have magnitude at least \(s^3-1\), giving product at least \((45/4)(3/2)s^{10}(s^3-1)^2\), also beyond the witness. Therefore exactly four readings equal 1, necessarily the positive ones.

Divide \(g-1\) by their monic quartic. The residual quadratic at \(s,3s,5s\) has signs \(+,-,+\), with the same triple constraint \(abc\ge4s^2-1\) and unique equality tuple \((1,4s^2-1,1)\). The original magnitudes are now \(15s^4a-1,9s^4b-1,15s^4c-1\). If \(abc\ge4s^2\), their product is at least \(2025 s^{12}abc(1-1/(3s^4))>2025s^{12}(4s^2-1)\), above the witness. This proves the exact formula and uniqueness. The seventh chart forces four exact matches, rather than merely a fourth congruence.
