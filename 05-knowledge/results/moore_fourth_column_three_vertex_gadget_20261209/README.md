# The fourth-column parity seam and the first three-vertex metric gadget

**9 December 2026.** Follow-up to the [27-site and parallel conjecture atlas](../ternary_27_metric_frobenius_parallel_20261209/README.md) and its [three-column coset bound](../ternary_27_metric_frobenius_parallel_20261209/PARALLEL.md#moore-no-single-translation-chart-for-the-saturated-degree-57-port-array). The gluing test is stronger than the standalone chart-count bound. Independently, on the pinned 27 points three extra vertices are necessary and sufficient to exclude the all-plus coloring class. These are restricted exact tests, not a degree-57 nonexistence proof or a new Hadwiger–Nelson bound. [Replay](replay.cjs).

## 1. A fourth coordinate prevents any exact full-port three-column coset chart

Suppose \(q=2p^e\) for an odd prime \(p\ge5\). Let an existing \(\mathrm{OA}(q^2,k,q,2)\), \(k\ge4\), have columns \(A,B,C,D,\dots\). Assume the common full set of \(q^2\) rows for \(A,B,C\) admits the coset chart of three index-\(q\) subgroups of a group of order \(q^2\). As in the earlier bound, reduction by the normal Sylow \(p\)-subgroup gives an order-four quotient, necessarily Klein four for the three distinct order-two subgroup images. Choose the two-valued coset label in each projection. These are balanced cuts of the \(q\) symbols and their three bits on any one row have constant XOR (the three nonzero characters of Klein four sum to zero, up to label shifts).

Now fix a **single symbol of \(D\)**. Its \(q\) rows contain each symbol of \(A\), of \(B\), and of \(C\) exactly once. The sum of the three bits across that fiber is \(3q/2\), odd. But the XOR of \(q\) copies of a constant is zero because \(q\) is even. This is already a contradiction in one fiber, independent of inter-chart transitions. Equivalently the odd-half subtable in the Latin-square picture has no transversal compatible with the fourth read. It uses strength two only. The standalone three-column group model remains valid, but it cannot extend even by one column.

Thus in the conditional 15-core Moore setup **each exact full-port coset view has at most two named directions**, not three. All 105 pair views are necessary in this class, and as views of an existing array they suffice: the pair-label map is a bijection onto the product of two \(q\)-symbol sets, which is the product coset chart. This is an indexing equivalence, not a construction of the array. Transitions between \((A,B)\) and \((A,C)\) are precisely \(q\) permutations of the second symbol, one along each fixed \(A\)-fiber, and may be nonlinear. They retain the row correspondence; replacing them by a third independent translation direction would reintroduce the contradiction.

**A lower bound on the hidden defect.** In any strength-two array on \(q^2\) rows with \(q/2\) odd, choose any balanced cuts on \(A,B,C\) and take their XOR, adjusted by any constant bit. Let \(S\) be the defect support where the result is one. Then:

- Every fiber of each other column has an **odd** number of points of \(S\), by the proof above.
- Every fiber of \(A,B,C\) has an **even** number of points of \(S\): the fixed bit there contributes an even total, while the other two each contribute the odd number \(q/2\).
- The eight triple-bit pattern counts are constant within each parity class. Indeed strength two makes all one- and two-bit Walsh coefficients vanish; only the constant and the third-order term survive. Hence \(|S|\) is a multiple of four.

Consequently the retained bit has support at least \(q+2\) rows and meets every symbol of every omitted column. At \(q=50\) this is **at least 52 marked rows**, a different estimate from the earlier 10,625-edit bound for a full 15-column coset table. Neither estimate claims attainment. In the candidate degree-57 construction the actual obstruction is to a common full-port coset model of each triple under the extreme 15-core hypothesis. Arbitrary OA or noncoset views remain possible.

## 2. A sharp three-vertex threshold for obstructing one coloring of the pinned chart

The [27-point chart](README.md) is \(P(x)=v_{x_1}+\zeta_2v_{x_2}+\zeta_3v_{x_3}\) with \(v=(0,1,(1+i\sqrt3)/2)\), \(\zeta_2=(3+4i)/5,\ \zeta_3=(5+12i)/13\). Its four coloring classes are the ternary affine formulas with slopes \((1,\pm1,\pm1)\), up to label permutations.

**Two do not suffice, for any class.** The replay first checks all 2,925 triples in the real quadratic ring after scaling lengths by 130. It finds 27 collinear triples and 540 noncollinear triples whose circumradius is 130. These are accounted for exactly by the 27 old centers, each with \(\binom63=20\) triples on its unit circle. Circumcenters of noncollinear triples are unique, so every exterior point has at most two old neighbors.

For two distinct exterior points, a failure of a specified three-color extension requires an edge between them and both to be forced to the same color. Each such point must be one of the two intersections of circles about a pair of old neighbors. The replay encloses all intersection coordinates on a fixed rational grid of spacing \(10^{-28}\), rounding products, quotients and square roots outwards. Of the pair-and-sign enclosures, 405 meet old centers. The true old centers account for exactly \(27\binom62=405\) incidences, so this removal does not discard exterior candidates. The remaining 237 are exterior. Over the four prescribed slopes there are 18,489 potentially same-forced-color pairs, none with squared-distance interval containing \(130^2\). The smallest certified separation exceeds \(0.3667\) in scaled squared units. Therefore every assignment on the old chart within the four classes extends after adding either one or two exterior points.

**Three suffice for the all-plus class.** Under the coloring \(x_1+x_2+x_3\), the three anchors \(P(j,j,j)\), \(j=0,1,2\), all have the same color. They form an equilateral triangle of side \(L=|A|\), with \(A=1+\zeta_2+\zeta_3=(129+112i)/65\), \(L^2=29185/4225\). If \(\bar v=(v_0+v_1+v_2)/3\), their center is \(c=A\bar v\). Choose \(B\) on the complex unit circle with \(|B-A|=\sqrt3\) and set
\[
                   y_j=c+B(v_j-\bar v).
\]
Such \(B\) exists because \(6<L^2<7\) implies \(|L-1|<\sqrt3<L+1\). The \(y_j\) form a unit equilateral triangle, and each \(y_j\) is at unit distance from its own anchor, since \(|v_j-\bar v|=1/\sqrt3\).

These new points are genuinely exterior. The two solutions are
\[
 B=\frac{A}{L^2}\left(\frac{L^2-2}{2}\ \pm\ i\sqrt{L^2-\left(\frac{L^2-2}{2}\right)^2}\right),
 \qquad
 \sqrt{L^2-\left(\frac{L^2-2}{2}\right)^2}=\frac{\sqrt{3\cdot4993}}{130}.
\]
The real radical is not in \(\mathbb Q(\sqrt3)\): its square is neither a rational square nor three times a rational square. Here \(4993\) lies strictly between \(70^2\) and \(71^2\) and is not divisible by 3. Thus \(B\notin\mathbb Q(i,\sqrt3)\); if any \(y_j\) coincided with an old point, division by the nonzero \(v_j-\bar v\) would put \(B\) in that field. All three new vertices are adjacent to vertices of the same specified color and hence cannot use it. Their triangle cannot be colored with the remaining two colors. Additional unit contacts, if any, do not invalidate the obstruction. This excludes only the all-plus coloring class of the pinned chart; excluding the other three classes remains separate.

The two parts illustrate a common discipline. Naming the shared rows forces an odd defect on each complementary fiber; naming actual Euclidean unit contacts determines a sharp gadget size for one fixed coloring. Neither obstruction follows just from a quotient state count.


## 3. A 36-point four-chromatic extension blocks all four old classes

The same construction works for the two other equilateral anchor triples \(P(j,j,0)\) and \(P(j,0,j)\). Their sum coefficients are \(A_{12}=(8+4i)/5\) and \(A_{13}=(18+12i)/13\). Each satisfies \(|\,|A_{uv}|-1\,|<\sqrt3<|A_{uv}|+1\), so the unit triangle with three unit links to the anchors exists by the same center-and-rotation formula, now with center \(A_{uv}\bar v\). The first triple is monochromatic for both old classes with \(\epsilon_2=-1\); the second is monochromatic for both with \(\epsilon_3=-1\). The original diagonal triple \(P(j,j,j)\) blocks the remaining all-plus class. Their union is therefore not three-colorable.

All nine auxiliary points are exterior and distinct. The new rotation radicals have square classes \(71,443,3\cdot4993\), respectively, as the numerator discriminants are \(100\cdot71,\ 676\cdot443,\ 3\cdot65^2\cdot4993\). Over \(K=\mathbb Q(i,\sqrt3)\) these give distinct quadratic extensions, since their pairwise ratios are neither rational squares nor three times rational squares. Each auxiliary point is in its indicated extension but not in \(K\). In particular no pair from two different triangles coincides. For the positive square-root choices in the replay, the graph is **exactly four-chromatic**. The outward-rounded overgraph of all possible unit pairs admits an explicit four-coloring: keep the old all-plus coloring, and color the three auxiliary triples respectively \((1,0,2),(1,0,2),(1,2,3)\) in the displayed order. The lower bound uses only the required triangle and anchor edges; extra contacts cannot destroy it.

This does not compete with [de Grey's five-color theorem](https://arxiv.org/abs/1804.02385). It is a geometric continuation of this specific ternary chart: two extra points cannot remove *any* of its four old classes; three already remove one, and nine remove all four. The exact smallest number that removes all four is not claimed.
