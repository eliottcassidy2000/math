# Quadratic book-size versus triangle degree-sum obstruction above Mantel

This strengthens the [previous cubic tradeoff](https://github.com/eliottcassidy2000/math/commit/d5a56833d430ad6942fa35c79ed36d4722f56576) between [Erdős #1033](https://www.erdosproblems.com/1033) and the above-Mantel part of [#600](https://www.erdosproblems.com/600). The fixed-book regime in #600 is below Mantel and is not settled here.

Let S be the largest sum of degrees on a triangle, b the largest edge codegree, and m the edge count. If m>n²/4 and S/n=3/2−3x with 0<x≤1/1000, then **b/n−1/6 ≥ (1/7)x²**. Along any such sequence with x→0 the liminf of (b/n−1/6)/x² is at least **2/11**. No construction matching the quadratic order is claimed.

## Extend the high-degree bipartition

Call a vertex low when its degree is at most (1/2−x)n, and let r be the low count. Every triangle meets the low set. The remaining induced graph H has minimum degree at least (1/2−x)n−r. For r/n≤1/15 and x≤1/1000 this exceeds 2|H|/5, so [Andrásfai–Erdős–Sós](https://doi.org/10.1016/0012-365X(74)90133-2) makes H bipartite, say X,Y. Each side has size at least (1/2−x)n−r and hence each has size at most (1/2+x)n. For any one vertex from X and one from Y, their *combined* number of missed opposite-side neighbors is at most |X|+|Y|−2((1/2−x)n−r)=2xn+r. Using separate worst cases would double-count the same high-vertex budget.

Delete the t vertices of original degree below Dn, for D=12/25. They are all low. The edge count drops by at most Dtn, while the Mantel threshold drops by tn/2−t²/4, at least Dtn when t≤r≤n/15. Thus the new graph is above Mantel, and each remaining low vertex has degree at least Dn−t there.

Suppose b/n≤1/6+1/1000. If a remaining low vertex sees both X and Y, use one of its edges on each side. Its opposite-side neighbors are pages of that edge except for those missed by the high endpoint. The two high endpoints miss at most 2xn+r in total. Thus its remaining degree is at most 2b+2xn+2r−t < Dn−t, impossible by 2(1/6+1/1000)+2/1000+2/15<12/25. A low vertex also cannot see neither side, by the degree floor. Place it opposite its high-side neighbors. If two adjacent low vertices now share a side, their common neighbors in the opposite high part number at least 2(Dn−r)−(1/2+x)n > b, another contradiction. This extends the bipartition over the retained graph, which cannot be above Mantel. Therefore **r>n/15** unless b/n−1/6>1/1000.

## Variance and the book bound

Write theta=r/n and V=Σ_v(d(v)−n/2)². Because the average degree is above n/2, the high group compensates at least the full negative offset of the low group. Cauchy's inequality gives
```
V/n³ ≥ x² theta + x² theta²/(1−theta) = x² theta/(1−theta).
```
The [Bollobás–Nikiforov book inequality](https://arxiv.org/abs/math/0405080), equation (8), says (6b−n)T≥b(V+n(m−n²/4)) for the triangle count T. Since T≤bm/3 and epsilon=b/n−1/6>0, this gives V≤n((2epsilon−1)m+n²/4), strictly less than epsilon n³/2 if epsilon<1/2. With theta>1/15 this yields epsilon≥x²/7. The case epsilon>1/1000 already beats the asserted bound.

For the asymptotic claim restrict to a subsequence where epsilon/x² stays bounded. Then V/n³=O(x²), so for any fixed D<1/2 the number t of vertices below Dn is o(n). Fix any theta₀<1/12, and choose D sufficiently close to 1/2 that 1/3+2theta₀<D and 2D−1/2−2theta₀>1/6. If r≤theta₀n, the same bipartition proof applies for small x: the high-degree bound still exceeds 2|H|/5, Mantel surplus survives t=o(n) deletions, the two-sided neighborhood bound tends to at most (1/3+2theta₀)n, and the same-side edge book bound tends to at least (2D−1/2−2theta₀)n. Hence theta>theta₀ and epsilon/x²≥2theta₀/(1−theta₀). Taking theta₀ up to 1/12 proves the claim.

## Tournament reading

Reverse exactly the pairs in G in a reference labelled tournament to obtain a second tournament. An edge of G is a disagreement, and each page a third name such that all three comparison signs disagree, regardless of which way either triangle is oriented. The two-side proof says that with too few low-degree names the retained disagreement pairs must all lie across one bipartition: the tournaments would agree separately on both shores. Too many disagreements survive for that to be possible. This reads a pair of registered tournaments, not the directed cyclic triangles of a single tournament.
