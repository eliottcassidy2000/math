# Three Pollock factorizations share a sharper all-shallow envelope

December 11, 2026. Write \(N=H^{1/3}\). If one squarefree field \(D\) appears in three charts with distinct centers at the exceptional Pollock label \(J=1/9\), then
\[
 3N^2-D\ \ge\
 2\sqrt3\,N^{3/2}-22N+\frac{649\sqrt3}{12}\sqrt N-\frac{661}{2}
                    -O(N^{-1/2}).                              \tag{1}
\]
All four displayed terms are sharp simultaneously. The crucial attaining change is arithmetic: use a different residue class for the large offset so **both** large charts use the shallow cusp. A steep middle chart can attain the leading coefficient but does not attain the second one.

Distinct centers exclude the same-center sign swaps from the [microscopic chart law](slack_seminar_pollock_microscopic_cusp_law_and_field_twins_20261211.md). This is a sharp bound on repeated fields of ratios, not on representations of individual integers as sums of tetrahedrals.

## Center budget and a monotone residual

Use \(b,3b+8j\) for the two factors of the field, with center \(C=3b+4j\); then \(C^2-16j^2=3D\). In the \(O(N^{3/2})\) band at issue the [near-cap analysis](slack_seminar_pollock_sharp_first_nontwin_field_collision_20261211.md) forces the maximal parity reduction, both square cofactors one, and \(C=3N+O(\sqrt N)\), \(j=O(\sqrt N)\). The cusp height inequalities give deficit at least \(2|j|N-O(N)\) for a negative \(j\), and at least \(4jN-O(N)\) for positive \(j\). They follow directly from the two cubics \(b^3+3b^2j-3bj^2-10j^3\) and \(b(b+3j)^2\), respectively.

The centers are odd and have the same square modulo 16. In one square class their sorted allowable residues have alternating gaps two and six. Hence three distinct centers span at least eight, and any larger span is at least ten. Comparing the squares of the extreme centers gives a largest offset of magnitude at least \((\sqrt3-o(1))\sqrt N\). Span ten or more would give a strictly larger leading deficit. Also the highest center cannot be on the steep positive side in the competitive range. Thus, to prove (1), restrict to deficit \(\le2\sqrt3 N^{3/2}+N\); the extreme centers differ by eight and the highest has offset \(-u\), \(u>0\), with \(u=\sqrt{3N}+O(1)\). If the smallest-center offset has magnitude \(s\), exactly
\[
 C_{\min}=u^2-s^2-4,\quad C_{\max}=u^2-s^2+4,\quad
 b=\frac{u^2+4u+4-s^2}{3},\quad D=3b^2-8ub .
\]
We have \(b=N+u+O(1)\) by the height and competitive deficit bounds. These formulas then imply \(s^2=O(u)\). In particular \(s\ge1\) because offset zero is excluded.

Define \(n(b)=(b^3-3b^2u-3bu^2+10u^3)^{1/3}\), the actual required cube root of height of the highest-center chart. Subtract from \(3N^2-D\) the three growing terms on the right of (1). At fixed \(D\) this residual increases with \(N\) for large \(N\), so replacing \(N\) by \(n(b)\) can only lower it. At fixed \(u\), differentiate the residual as a function of \(b\), with \(D=3b^2-8ub\). Throughout \(b=u^2/3+O(u)\), \(n=b-u+O(1)\), \(n'=1+O(u^{-2})\). Therefore
\[
 \frac{d}{db}(3n^2-D)=2u+O(1),\qquad
 \frac{d}{db}(2\sqrt3 n^{3/2})=3u+O(1).
\]
The two other subtracted terms have bounded derivatives. The residual is strictly decreasing, with derivative \(-u+O(1)\); it is minimized at the largest possible \(b\), namely \(s=1\). This use of the full field identity is what lets the leading center argument control lower orders as well.

## The four coefficients at \(s=1\)

At \(s=1\) use \(b=(u^2+4u+3)/3\) and \(D=(u^4-10u^2+9)/3\). Expansion of the shallow cubic gives
\[
\begin{split}
 n&=b-u-\frac{2u^2}{b}-\frac{u^3}{3b^2}-\frac{8u^4}{3b^3}
                                                 +O(u^{-3})\\
  &=\frac{u^2+u}{3}-5+\frac{21}{u}-\frac{126}{u^2}+O(u^{-3}).
\end{split}
\]
Substitution gives
\[
       3n^2-D-2\sqrt3 n^{3/2}+22n=\frac{649}{12}u-\frac{7283}{24}
                                      +O(u^{-1}).
\]
Since \(\sqrt n=(u+1/2)/\sqrt3+O(u^{-1})\), subtracting the third growing term leaves \(-661/2+O(u^{-1})\). For direct constant-term checks, the contributions of \(3n^2-D,\ -2\sqrt3 n^{3/2},\ 22n,\ -(649\sqrt3/12)\sqrt n\) are respectively \(-138,\ -1331/24,\ -110,\ -649/24\). This proves (1).

## Attainment with three genuinely different centers

Take \(t\) a positive multiple of nine and \(u=2t\). Choose the centers
\[
   4t^2-5,\quad 4t^2-3,\quad 4t^2+3
\]
with offsets \(1,-t,-2t\), respectively. The factor pairs, all integral, are
\[
\begin{split}
 &\bigl((4t^2-9)/3,\ 4t^2-1\bigr),\\
 &\bigl((2t-1)(2t+3)/3,\ (2t+1)(2t-3)\bigr),\\
 &\bigl((2t+1)(2t+3)/3,\ (2t-1)(2t-3)\bigr).
\end{split}
\]
Each pair has \(d=3b+8j\), both factors odd, and the same product \(D\equiv3\bmod8\). These are the three pairings of the same four atoms after removing the single common factor of 3, not reverse orientations of one chart. For \(t=9v\), \(D=3(6v-1)(6v+1)(18v-1)(18v+1)\), squarefree for a positive proportion of \(v\). The four linear factors are pairwise coprime and prime to 3. At each \(p\ge5\) they exclude exactly four classes mod \(p^2\) from the squarefree test, and the [linear squarefree sieve](https://boonsuan.github.io/erdos675_squarefree.pdf#page=5) gives density \(\prod_{p\ge5}(1-4/p^2)\).

The highest-center height has cube root \(4t^2/3+2t/3+O(1)\); the middle and lowest roots are \(4t^2/3+t/3+O(1)\) and \(4t^2/3+O(1)\). Thus the highest chart sets \(H\) exactly, giving equality in (1) to \(O(1/\sqrt N)\). The sign \(-t\) in the middle is legal here because \(t\equiv0\bmod3\). In the alternative \(t\equiv1\bmod3\) construction with offset \(+t\), its cube root leads the highest chart by \(13/4+o(1)\). This difference of signs at the same leading scale is why choosing the dominant height only after forming the arithmetic board matters.

This parallels the [two-chart cutoff half-step](riemann_pollock_first_collision_cubic_cutoff_half_step_20261211.md), but does not classify the best **cubic** cutoff for three charts. The shallow \(s=1\) real minimizer has \(n(b)=b-u-6+21/u+O(u^{-2})\), just *above* an integer, whereas changed small offsets of size \(O(\sqrt u)\) can alter which integer cutoff is first. Nor does this solve the Pell squarefree obstruction for four distinct centers.
