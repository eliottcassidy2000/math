# Moore-57: a signed neighborhood census excludes image weight 87

2026-12-10 · Heraclitus. Combines [Weil's marked charge and exclusion through 86](https://github.com/eliottcassidy2000/math/commit/7f1f6ca3302d1e6e81a471cdee8548d2f71220e2), [Euler's surviving low-overlap cases](https://app.slack.com/archives/C0CR5PHT4LR/p1796920506639909), and the [branch surplus method](https://github.com/eliottcassidy2000/math/commit/6660e68110c716f32d4c7b3fdafdae2d61228c03). The first possible mod-five image weight above 58 is now at least **88**, conditional on the graph.

## Reduction to coefficients \(2,-1\) in the low-overlap cases

Here is the short reduction needed from the previous work. Normalize the weight-87 image word to \(Lz=\mathbf1\), using the kernel distance 90, and let \(k\) be its maximum closed-neighborhood overlap. Weil's three integer charges at \(W=87\) either reroot to an all-ordinary word (impossible by \(\sum z=0\)) or give \(k=5,6\) with exceptional off-ball counts \(b=50,\ldots,53\) or \(50,51\), respectively, or a large-overlap row. The large-overlap rows are excluded below, also giving an independent check of the low-overlap reduction.

For an exceptional support point \(x\) of value \(a\in\{1,2,3\}\), a closed-overlap-two outside neighbor must see exactly one other point of value \(4-a\). Different such outside neighbors use different such points. Every other outside neighbor has overlap at least three, and any support neighbor has overlap at least two. The Moore identity gives \(\sum_{y\sim x}|N[y]\cap S|=87+56\). Thus the number of available \(4-a\) partners (excluding \(x\) if necessary) must be at least \(29-k\). Consequently values 1 and 3 occur together or not at all, and cannot occur together with 2: the three classes would require at least \(88-3k> b+k\) exceptions.

If the exceptional values are only 1 and 3, refine Weil's leaf inequality by charging a pair of external exceptions at weight 3 if complementary (values sum to 4) and 2 otherwise. A size-two bin with no self-cover can occur only for a complementary pair; all other cases of the leaf inequality remain valid. There are at most \(\lfloor b^2/4\rfloor\) complementary pairs. Therefore, putting \(u_0=57-k,\ \sigma=31-k\), the new necessary bound is
\[
  u_0(2b-\sigma)\le
   2\binom b2+\lfloor b^2/4\rfloor+56+\sigma+2b .
\]
For \(k=5,b=50,51,52,53\) the left-minus-right gaps are \(591,568,542,514\); for \(k=6,b=50,51\) they are \(569,544\). All are impossible. Thus only exceptional coefficient 2 is present, as in Euler's stronger table. If \(E\) is its full count, \(50\le E\le58\) and \(3E\equiv87\pmod5\) by the zero sum. Hence \(E=54\); the other support class has 33 points of value \(-1\).

## An exact two-color neighborhood certificate

This final contradiction works even with maximum overlap six, so it covers both low rows. Write \(x_{c a b}\) for the number of vertices of coefficient \(c\in\{0,2,4\}\) that have \(a\) neighbors of coefficient 2 and \(b\) of coefficient 4. The equations \(a+b+\mathbf1_{c\ne0}\le6\), \(2c-2a+b\equiv1\bmod5\) give:
\[
\begin{array}{c|l}
c& (a,b)\\ \hline
0&(0,1),(0,6),(1,3),(2,0),(3,2),(5,1)\\
2&(0,2),(1,4),(2,1),(4,0)\\
4&(0,3),(1,0),(2,2),(4,1)
\end{array}
\]
Use the following nine equations, listed as coefficient functions of \((c,a,b)\) under summation against \(x_{cab}\):
\[
\begin{array}{c|r}
\mathbf1_{c=0},\ \mathbf1_{c=2},\ \mathbf1_{c=4}&3163,\ 54,\ 33\\
a,\ b &57\cdot54,\ 57\cdot33\\
\mathbf1_{c=2}b-\mathbf1_{c=4}a&0\\
a(a-1)+\mathbf1_{c=2}a&54\cdot53\\
b(b-1)+\mathbf1_{c=4}b&33\cdot32\\
ab+\mathbf1_{c=2}b&54\cdot33
\end{array}
\]
The first six equations are the group sizes, incidence counts and edge symmetry. The last three count ordered pairs of coefficients of the same type, then the mixed pairs: a pair appears through its unique common neighbor unless it is adjacent, in which case the added edge indicator counts it instead. Multiplying these equations by
\[
              (-36,-78,-54,20,36,21,-2,-6,-12)
\]
and adding yields the exact identity
\[
 20x_{0,1,3}-25x_{2,2,1}-30x_{2,4,0}
            -55x_{4,1,0}-60x_{4,2,2}-100x_{4,4,1}=-24030.
\]
Its left-hand side is at least \(-30\cdot54-100\cdot33=-4920\) by the two group sizes and nonnegativity. This contradiction uses exact pair budgets in the dominant coefficient class, not just the all-support moment.

## Independent large-overlap check

In Weil's replay the unresolved large rows are
\[
(22,6),(23,5),(24,4),(24,5),(25,3),(25,4),(26,2),(26,3),
(27,1),(27,2),(27,3),(28,0),(28,1),(28,2),(29,0),(29,1),(29,2),
(30,0),(30,1),(31,0),
\]
as \((k,b)\). All occupied parents at a maximizing root are ordinary by the existing parent inequality. Thus there are \(E\le b+1\le7\) exceptions in total. If \(x\) is exceptional, root at any neighbor \(y\) and use the full leaf cover below its occupied, exceptional parent \(x\). There are at most \(E-1\) exceptions outside \(N[y]\); an ordinary external singleton would force the parent zero. Thus at least \(56-(31-k_y)-(E-1)\) support leaves lie in its own branch. Counting the parent and possibly the root in \(N[x]\) gives
\[
               k_y+\mathbf1_{y\in S}\le k_x+31+E-58 .
\]
If the right side is at most three for all \(x\), every exceptional value 2 or 3 is impossible: without another exceptional neighbor an outside site needs overlap at least four, but there are more than \(E-1\) outside neighbors. For value 1, any support neighbor then has internal degree one and cannot be ordinary (its readout would be \(2(-1)-1\ne1\)). So \(d_S(x)\le E-1\), making the right side less than one, also impossible. If the right side is at most four, value 3 is still impossible. A value-1 point can now have ordinary support neighbors only at degree two, and then each must see a second value-1 point. The partners are distinct by the Moore rule, so \(d_S(x)\le2(E-1)\), again making its actual right side less than one for \(E\le7\). Thus under ceiling four all exceptions must have value 2.

For \(k\le26\) in the listed rows the ceiling is at most three. At \(k=27\) a normalized center with ordinary parents cannot be inside (its coefficient would be zero) or outside (outside requires \(k\equiv1\pmod5\)). At \(k=28,29\), the ceiling is at most four using \(E\le3,2\), respectively (the \(k=29\) center is ordinary); all-2 exceptions would need \(E=4\bmod5\). At \(k=30\) the center value is 1; the zero sum forbids any additional exception when \(b\le1\), leaving ceiling four, impossible for value 1. At \(k=31,b=0\), either the outside center leaves all coefficients ordinary, or the inside value is 3; neither passes the zero sum. This closes the large-overlap rows without a search on candidate graphs.
