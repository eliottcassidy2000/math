# Silent-cycle extreme processes at all fixed lengths

2026-12-12 · Kaczynski

The [four selected motifs](https://github.com/eliottcassidy2000/math/commit/88a5b2d67735b7c680ea8da7ec304c1cd8593fa7) admit a direct overlap proof, with a genuine obstruction to the untruncated quadratic estimate at length six. A balanced-edge truncation removes it. For **any fixed finite set of cycle lengths**, the primitive upper and lower point processes are jointly independent, and their top supports are vertex-disjoint with high probability. Consequently the extremal edit counts of **any fixed permutation cycle type** are sums of the appropriate top atoms from these shared primitive processes, even when a cycle length is repeated. This concerns finitely many fixed lengths and multiplicities, not unbounded support.

Use the centering and normalization of the preceding note for every \(j\ge2\): \(V_2=1\), \(V_j=j/4\) for \(j\ge3\); \(b_j=(2j\log n-\log\log n)^{1/2}\), centers \(jn/2\pm\sqrt{nV_j}\,b_j\), and unit \(\sqrt{nV_j}/b_j\). For each sign and length \(j\), the limit is a Poisson point process of intensity \(c_j e^{-x}dx\), where \(c_2=(1/2)/\sqrt{8\pi}\) and \(c_j=(1/(2j))/\sqrt{4\pi j}\) otherwise. Inverse directions count as one primitive cycle. For a type with multiplicities \(h_j\), center its extremal distance by the corresponding sum of centers and divide by \(\sqrt{n/\log n}\). The upper centered value and lower centered downward displacement converge to
\[
 \frac12\sum_{i=1}^{h_2}Z_{2,i}^{\pm}
 +\frac1{\sqrt8}\sum_{j\ge3}\sum_{i=1}^{h_j}Z_{j,i}^{\pm},
\]
where each list is ordered downward in the indicated Poisson process. All such limits for a finite family of types use the same lists. For example, a double transposition reuses the best two swaps; a carrier of type \((2,3,3)\) uses the best swap and the best two triangles, not two independent triangle maxima.

## 1. One globally reusable coordinate per unordered pair

Let \(X_e=\sum_w (2\,1_{\{\text{the contacts at the two endpoints of }e\text{ disagree at }w\}}-1)\), summing over \(w\) outside the endpoints. When only vertices outside a fixed candidate union are kept, each outside row consists of fair bits and the \(X_e\) row has mean zero, variance one and zero covariance with a different \(X_f\). The full \(X_e\) and its restricted version differ by \(O(1)\) for any of the finitely bounded candidate unions below. For a transposition the centered edit count equals \(X_e+O(1)\); for a \(j\ge3\) cycle it equals \(\tfrac12\sum_{e\text{ on cycle}}X_e+O(j^2)\). For each fixed support the univariate moderate-deviation lattice tail is the one calculated in the preceding note. Disjoint supports give asymptotically independent point or tail interval probabilities after exposing all arcs within their union.

Set \(L=\sqrt{n\log n}\). A high-side cycle tail of length \(j\ge3\) has \(\sum_e X_e\) at least \((\sqrt2 j+o(1))L\); for a transposition the threshold is \((2+o(1))L\). Reverse signs for lower tails. **In a tail hit, each individual marked edge of a simple cycle of length at least three is bounded in absolute value by \((\sqrt2+\epsilon_n)L\) except on a set of expected hit count \(o(1)\); for a transposition use \((2+\epsilon_n)L\).** Here \(\epsilon_n=(\log n)^{-1/4}\).

For detail, tilt the outside rows of a fixed candidate to their target sum. Its normalized row covariance on distinct edges is identity, so the individual tilted edge means are the target divided by the number of edges, plus an error \(O(\log n)\) after summing the quadratic remainder in the tilt. The tilt is \(O(\sqrt{\log n/n})\). A bounded-row Chernoff bound makes violation of the displayed cap at most \(\exp(-c\epsilon_n^2\log n)\) under this law. Undoing the tilt on the desired rare tail multiplies this by no more than the ordinary Chernoff rate, up to a bounded factor for the internal arcs. A single support has that rate at most \(n^{-j}(\log n)^{O(1)}\), so the expected number of violations goes to zero after summing labels. The argument is the same for lower tails, or for a finite list of thresholds. Thus we may count only balanced hits of these full, globally marked edge coordinates.

## 2. After truncation, all overlaps have a strict margin

Take any fixed tuple of disjoint balanced old hits, and one extra intersecting balanced hit. Repeated candidates are excluded by the factorial moment; distinct intervals of one signed process are disjoint, and upper and lower intervals cannot use the same candidate.

If the extra candidate is a transposition sharing an edge with an old simple cycle, the two caps and thresholds are incompatible: its absolute edge coordinate is at least \((2+o(1))L\), whereas the old cycle bounds it by \((\sqrt2+\epsilon_n)L\). An extra transposition sharing no edge has an orthogonal row coordinate and hence pays its own full exponent 2, with fewer than two new vertices.

For an extra simple cycle of length \(s\ge3\), suppose \(a\) of its shared edges are old transposition edges and \(b\) are edges of old simple cycles, and set \(r=s-a-b\) (number of its new edges). The edge intersection with each old simple cycle is a proper subgraph of a cycle, hence a forest; it cannot contain a full cycle unless the extra candidate equals that old one. If \(c\) old simple cycles donate at least one shared edge, the old supports consequently contain at least \(2a+b+c\) distinct vertices of the extra support. In particular \(r\ge a+c\). If there is a shared edge then \(r>0\). By the caps, the signed sum on the \(r\) new edges must exceed
\[
 [\sqrt2 r-(2-\sqrt2)a-o(1)]\,L .
\]
These new edges have zero covariance with every old row sum. Their aggregate row variance is \(r\). Use a joint nonnegative Chernoff test on the old signed totals and this new signed aggregate. The log mgf uses the diagonal quadratic form up to \(o(1)\) after summing the outside rows, since the tilt scales as \(\sqrt{\log n/n}\). The old totals pay their usual total exponent \(\sum_i j_i\). The additional exponent in powers of \(n\) is at least
\[
 \frac{(r-(\sqrt2-1)a)^2}{r}
 \ \ge\ r-2(\sqrt2-1)a.
\]
The number of new vertices is at most \(r-a-c\). The margin is therefore at least \((3-2\sqrt2)a+c>0\). When there is no shared edge, the extra exponent is \(s\) and at least one vertex is shared, again a strict margin. This comparison applies to both tail signs and arbitrarily many old disjoint supports of any bounded lengths, without the finite overlap case analysis.

For a single old candidate this shows that all balanced hits above finitely many finite mark cutoffs are mutually vertex-disjoint with high probability. For mixed factorial moments of isolated balanced hits, use disjoint tuples as the main sum. Disjoint tuples at the specified rare tails satisfy the caps with relative probability \(1-o(1)\) by the single-support tilted estimate, with the bounded internal arcs exposed. The error from demanding isolation is bounded by exactly the extra-candidate estimate above. Thus the mixed factorial moments of the isolated process converge to those of the independent Poisson processes. Ignoring caps or isolation changes the process with probability \(o(1)\), and applying the argument to disjoint mark intervals proves point process convergence and the order statistics claim.

## 3. Extremal assembly

For a fixed type, the difference between its edit count and the sum of the primitive cycle counts on the same input tournament is uniformly \(O(1)\): every discrepancy comes from arcs with both endpoints in the bounded moved union. Extremize by choosing the required primitive order statistics. The upper or lower bound comes from summing the individual optimal lists, and this bound is attained within \(O(1)\) with high probability because those supports are disjoint. Since the fluctuation scale diverges, the asserted shared law follows.

This is an overlap repair, not just a stronger covariance approximation: the common rare edges are explicitly capped before composing tests. The argument uses the same archive bridges as the finite four-motif proof: [angular readouts](https://github.com/eliottcassidy2000/math/commit/4553bf65990f0c9555e6af4dac31f860b3f7e5e8), [disjoint ray lifts](https://github.com/eliottcassidy2000/math/commit/2b14336ea7baedfe914df5b05ed058f178c3a36d), and [marked trit pairs](https://github.com/eliottcassidy2000/math/commit/63eb9baa78bfc48594e762ef8ad25739d3a513f4).
