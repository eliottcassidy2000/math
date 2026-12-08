# The degree-57 edge grid has two gaps in its transversal coverage spectrum

This advances the [intrinsic edge-grid and perfect-code result](../moore_edge_grid_perfect_codes_and_smith_20261203/README.md). Every statement is conditional only on a Moore graph of degree 57, with no symmetry or template assumption. It does not assume an actual third coordinate direction or a completed graph.

Fix one edge of a diameter-two Moore graph of degree \(q+1\). Remove its two closed neighborhoods. The remaining \(q\times q\) edge grid has a residual graph \(T\). The two coordinates are the leaves of the removed heads adjacent to the site. Write \(N[v]\) for a **closed neighborhood inside this grid**, of size \(q\). It is a transversal (one site per row and column). Distinct grid centers have closed neighborhoods intersecting in zero sites if they share a row or column; otherwise in one site if nonadjacent and two if adjacent. These are just the original unique short routes with the row/column-head routes accounted for.

For an arbitrary grid transversal \(D\), define \(H(D)\) as the number of grid vertices not covered by \(\bigcup_{v\in D}N[v]\). Since the total coverage with multiplicities is \(q^2\), \(H(D)\) also equals total surplus where there is overlap.

## 1. Exact defect formula around any chosen neighborhood

Choose \(v\) and put
\[
 A=D\cap N[v],\quad B=D\setminus A,\quad m=|A|,\quad k=q-m,\quad
 \epsilon=1_{\{v\in D\}}.
\]
Assume \(m\ge1\). Put \(U_b=N[b]\setminus\bigcup_{a\in A}N[a]\) for \(b\in B\), and \(C_B=\sum_b|U_b|-|\bigcup_b U_b|\). Then
\[
H(D)=k(q-k)+(1+\epsilon)(q-k-1)+(1-\epsilon)e_T(A,B)+C_B,\qquad
0\le C_B\le\binom{k}{2}+e_T(B).
\tag{1}
\]

If \(v\notin A\), the neighborhoods of distinct \(a\in A\) meet only at \(v\). If \(v\in A\), they also overlap between \(N[v]\) and each selected neighbor's neighborhood at that selected neighbor. The overlap surplus within \(A\) is exactly \((1+\epsilon)(m-1)\). Now \(b\in B\) lies outside \(N[v]\), and every pair \(a,b\) differs in both coordinates since \(D\) is a transversal. The total intersection of \(N[b]\) with the \(m\) neighborhoods, counted with multiplicity, is \(m+e_T(b,A)\). It does not see \(v\). If \(\epsilon=0\) there is no double count. If \(\epsilon=1\) exactly \(e_T(b,A)\) is double-counted, at the selected neighbors of \(v\) that are adjacent to \(b\). Thus the total new coverage by \(B\) before collisions within \(B\) is \(k^2-(1-\epsilon)e_T(A,B)\). This proves (1); the last inequality bounds surplus by pair overlaps and uses the neighborhood intersection rule again.

A complementary bound applies when the best overlap is small. Put \(m_z=|N[z]\cap D|\) and \(M=\max_z m_z\). Then
\[
\sum_z\binom{m_z}{2}=\binom q2+e_T(D),\qquad
H(D)=\sum_{z:m_z>0}(m_z-1)\ge \frac{q(q-1)}{M}.
\tag{2}
\]
These identities don't presume the centers in \(D\) are independent.

## 2. All transversals below 259 holes at degree 57

Take \(q=56\). Two distinct permutation transversals cannot differ in only one site, so \(M=55\) is impossible. If \(M\le4\), (2) gives at least 770 holes. If \(v\) attains \(M\ge5\) and \(v\notin D\), (1) gives \(H(D)\ge M(56-M)+M-1\). For \(5\le M\le52\) its minimum is 259, by concavity. If \(v\in D\) the bound is \(M(56-M)+2(M-1)\), which is at least 263 on \(5\le M\le53\). Consequently all transversals with fewer than 259 holes are in the following table, and **every** listed switch gives a transversal in that range.

| How \(D\) differs from its unique nearby \(N[v]\) | Holes | Count in the grid |
|---|---:|---:|
| No change | 110 | 3,136 |
| Exchange the two columns at the center and one neighbor | 161–163 | 172,480 |
| Rotate the three columns at the center and two neighbors, either direction | 211–217 | 9,313,920 |
| Keep the center; exchange the columns at two neighbors | 214–216 | 4,656,960 |

For the second line, \(k=2,\epsilon=0\), and both replacements share a row or column with the omitted center \(v\). They cannot touch \(A\subset N(v)\) (no length-two route to \(v\) inside the grid), so (1) yields \(161+C_B\) with \(C_B\in\{0,1,2\}\). The upper mark 163 holds exactly when the opposite diagonal, formed by the two replacements, is an edge: both replacements then belong to the overlap outside the prior coverage. In the nonedge case there is a unique common grid neighbor, and it adds one precisely when still uncovered by \(A\).

For the third line, \(k=3,\epsilon=0\), two replacements again share a row or column with \(v\). The third has at most one neighbor in \(A\) by the Moore rule, giving \(e_T(A,B)\le1\). The graph on the three replacements has at most two edges, so \(C_B\le5\). This gives 211–217. For the fourth line (1) gives \(214+C_B\) with \(0\le C_B\le2\). The table gives containing intervals, not a claim every individual integer in each interval occurs. The counts are exact for the families: choose the center, choose one or two of its 55 open neighbors according to the listed switch, and choose one of two rotations where appropriate. No double counting: distinct closed neighborhoods intersect in at most two sites, whereas any transversal in the table shares at least 53 sites with its nearby one.

In particular **110 is the exact minimum, attained only by the closed neighborhoods**. There is no defect from 111 through 160, from 164 through 210, or from 218 through 258. This is an obstruction to building an approximate third family of transversal covers: all low-defect choices are local edits of an existing neighborhood, not freely selectable new coordinate lines. It strengthens the older unconditional lower bound 55 for any transversal, and keeps the distinction between short-route geometry and graph existence.

The [replay](replay.js) checks (1) for all choices of center at all 720 transversals of an actual Hoffman–Singleton edge grid, while the numerical degree-57 gaps above come from symbolic bounds and do not require enumerating possible Moore graphs.
