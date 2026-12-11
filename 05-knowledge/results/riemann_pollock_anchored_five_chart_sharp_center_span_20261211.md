# Anchored five-chart Pollock collisions need center span 216

December 11, 2026. The [fixed-anchor obstruction](hadamard_pollock_fixed_anchor_five_chart_ramified_phase_20261211.md) says that an unbounded squarefree five-chart family in a fixed square-root band needs an anchor divisible by 18 and two double root pairs of squareclasses 1 and 3. Optimizing those pairs strengthens the center-span bound to **216**, and only two gap patterns can attain it. There is an exact squarefree example at span 216 with five positive primitive charts. Infinitely many squarefree fields along the relevant Pell orbits remain open.

By comparison, the [unrestricted five-chart argument](hadamard_pollock_center_24_wedge_five_chart_obstruction_20261211.md) gives span 32: it does not assume that any one offset is fixed as the field grows. This note concerns the genuinely anchored regime, so the bounds need not coincide.

## Positive paired gaps and their parity

Fix a nonzero anchor offset with absolute value \(s\). For an anchor center \(C\), the field is \(D=(C^2-16s^2)/3\). In a fixed square-root band, all other center gaps are bounded as \(C\to\infty\), by subtracting their norm identities; they must eventually be positive because a fixed negative gap makes the new offset square negative. Write a positive gap as \(2a\). The new offset satisfies
\[
                 4j_a^2=aC+a^2+4s^2.
\]
Two different half-gaps \(a,a'\) share the zero in \(C\) of their linear polynomials if and only if \(aa'=4s^2\). Any three distinct zero locations would give a genus-one cover of the \(C\)-line by adjoining the three square roots (eight sheets, index two at the three roots and infinity), hence only finitely many integral points by Siegel. There are only finitely many bounded gap patterns. Thus any unbounded five-chart sequence must have two doubled pairs.

Here are the local restrictions used in the optimization. In a doubled pair, the two half-gaps have the same squareclass \(w\in\{1,3\}\), so write
\[
      a=wr^2,\quad a'=wr'^2,\quad rr'=2s/w,\quad
      C+a+a'=w v^2 .
\]
For a prime \(\ell\ge5\) with \(0<v_\ell(a)<2v_\ell(s)\), \(\ell\) divides both \(a,a'\) but not \(C\), since \(D\) is squarefree; thus the valuation of \(a(C+a+a')\) is even only when \(v_\ell(a)\) is even. At the endpoint that valuation in \(a\) is already even. The same argument uses oddness of \(C\) at 2. At 3, the odd squareclass is impossible when \(v_3(s)=1\): squarefreeness forces \(C/3\equiv0\bmod3\), and then \(C/3+r^2+r'^2\equiv2\bmod3\) cannot be a square. So the class-3 pair requires \(9\mid s\). Two pairs from the same squareclass would give a fixed nonzero difference of squares in their two \(v\)'s; there are finitely many such integer solutions. Thus both classes are required.

The mod-4 rule is particularly useful:
- if one of \(r,r'\) is odd, then \(v\) must be even to make \(j_a=wrv/2\) integral, and \(C\equiv-w\bmod4\);
- if both are even, then \(v\) is odd because \(C\) is odd, and \(C\equiv w\bmod4\).

Therefore for opposite squareclasses, exactly one pair has both roots even. In particular \(18\mid s\). In the squareclass-one pair the two roots cannot *both* be divisible by three: since \(9\mid s\) and \(D\) is squarefree, \(v_3(C)=1\), whereas then \(C+r^2+r'^2\) would have valuation one and could not be square.

## Sharp gap table below and at 216

A pair of distinct half-gaps has largest full gap strictly exceeding \(4s\). To have span at most 216 we therefore need \(s=18\) or 36, and max half-gap at most 108. List the possible pairs from \(rr'=2s/w\), dropping the squareclass-one case where \(3\) divides both roots:
\[
\begin{array}{c|c|c}
s & w=1 & w=3\\\hline
18 &(16,81)&(27,48),\ (12,108)\\
36 &(64,81)&(48,108).
\end{array}
\]
At \(s=18\), the pair \((27,48)\) has one odd root just as \((16,81)\) does, so the mod-4 condition excludes their combination. Both remaining possibilities have span exactly 216:
\[
\begin{array}{c|l|l}
s&\text{five center positions after subtracting }C&\text{Pell equation}\\\hline
18&0,\ 24,\ 32,\ 162,\ 216&U^2-3V^2=-23,\ C=U^2-97\\
36&0,\ 96,\ 128,\ 162,\ 216&U^2-3V^2=-11,\ C=U^2-145 .
\end{array}
\]
In both rows \(U\) is even and \(V\) odd. This table gives the sharp finite arithmetic obstruction without pretending to prove squarefreeness on either full Pell orbit.

At \(s=18\), \((U,V)=(9722,5613)\) is already a squarefree witness:
\[
 C=94{,}517{,}187,\qquad
 D=2{,}977{,}832{,}879{,}462{,}595
  =3\cdot5\cdot7\cdot11\cdot19\cdot41\cdot59\cdot71\cdot73\cdot79\cdot137.
\]
It is reached by three applications of \((U,V)\mapsto (7U+12V,4U+7V)\) to \((2,3)\). The five exact charts are
\[
\begin{array}{r|r|r|r}
\text{gap}&j&b&3b+8j\\\hline
0&-18&31505753&94517115\\
24&-16839&31528189&94449855\\
32&-19444&31531665&94439443\\
162&-43749&31564115&94342353\\
216&-50517&31573157&94315335
\end{array}
\]
In each row the factors multiply to \(D\), and substituting into the [exact cusp coordinates](slack_seminar_pollock_microscopic_cusp_law_and_field_twins_20261211.md) yields all positive entries. The largest height among the five charts is \(31322835045543575898305\).

As an asymptotic consequence, any unbounded fixed-anchor squarefree five-chart sequence in the \(O(N^{3/2})\) deficit range has leading normalized deficit at least **18**, not only the unrestricted \(4\sqrt3\). With \(N=H^{1/3}\), center gap at least 216 means the squared center difference is at least \((6\cdot216-o(1))N\). So the largest offset is at least \((9-o(1))\sqrt N\), and even the shallower cusp costs \(2|j|N-O(N)\). On the 18-anchor rail, the gap-216 and gap-162 charts, as well as the gap-24 chart, can always take the shallow sign because both center and offset are divisible by 3. The only possibly steep chart is gap 32, and its leading cost would be \(8\sqrt3<18\), so it cannot dominate. Thus infinitely many squarefree specializations of that particular Pell rail would attain 18. On the 36-anchor rail, the gap-128 chart instead needs the shallow sign; with \(U>0\) this requires \(U\equiv1\pmod3\). The explicit minimal-span witness does not by itself give squarefree infinitude.
