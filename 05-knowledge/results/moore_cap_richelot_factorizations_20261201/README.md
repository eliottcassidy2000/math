# The Richelot fifteen inside full Moore cap factorizations

**2026-12-01.** Follow-up to the [four-bit atlas](../fifteen_binary_geometry_moore_obstruction_20261201/README.md), [zero-or-two cap law](../moore57_aliquot_caps_zero_or_two_20261201/README.md), and [marked Ramanujan window](../moore57_ramanujan_marked_window_20261201/README.md). This gives a literal perfect-matching realization of the six-label geometry, distinct from the ruled-out 15-word shortening. The degree-57 arguments assume a **full 58-center cap** in a Moore graph; they do not assert that such a cap or graph exists.

## 1. One factorization for every pair of centers

Let \(U\) be a full \((d+1)\)-cap in an odd-degree diameter-two Moore graph: \(U\) is independent and every vertex has zero or two neighbors in \(U\). Let \(M\) be the midpoint vertices, one for each unordered pair of centers. Let \(R\) be the remaining vertices off \(U\). Identify \(M\) with the edge set of \(K_{d+1}\).

For a midpoint \(p\) let \(F(p)\) consist of \(p\) and its neighbors in \(M\). For \(r\in R\), let \(F(r)\) be its neighbors in \(M\). Each \(F\) is a perfect matching on \(U\): for each center not already adjacent, the unique two-step route uses a midpoint, and each such midpoint accounts for two centers. In particular a midpoint has \((d-1)/2\) midpoint neighbors and \((d-3)/2\) remote neighbors, and a remote vertex has \((d+1)/2\) midpoint and \((d-1)/2\) remote neighbors.

Disjoint pair labels \(p,q\) occur together in two rows exactly when their midpoints are adjacent, in \(F(p),F(q)\). Otherwise the midpoints have a unique common neighbor off \(U\), giving one row. Intersecting labels can never occur together in a matching. Three disjoint labels occur together at most once: any double occurrence would make all three midpoint edges adjacent to one another, a triangle. Thus at \(d=7,57\) the matching rows are all distinct.

Now fix \(p\). Remove its own row \(F(p)\), and delete \(p\) from the other rows containing it. Each pair on the remaining labels is now covered exactly once. This is a **one-factorization of \(K_{d-1}\)**. The omitted row, with \(p\) deleted, is a distinguished extra perfect matching. Its edges use *different* factors: otherwise two rows would have \(p\) and two further pairs in common. More precisely, its \((d-1)/2\) edges have colors exactly the midpoint-rooted factors \(F(q)-p\) with \(q\sim p\); the \((d-3)/2\) remote-rooted factors receive none. This is a rainbow constraint on the marked factorization.

* **Hoffman–Singleton:** \(K_6\) has the fifteen possible perfect matchings that also index the geometric Richelot kernels and the repo's marked Pollock charts. In a concrete cap chart, five of them partition all fifteen edges and a sixth, distinguished matching doubles three edges. Its three edges come from three different factors. This is a literal six-label realization, not just another count of fifteen.
* **Degree 57:** a full cap requires **1,653 coupled factorizations of \(K_{56}\)**, one per pair of centers. Each has 55 factors split into 28 midpoint-rooted and 27 remote-rooted ones. Each has a distinguished extra matching meeting exactly the 28 midpoint-rooted factors, once each. The same rows occur in many charts; these are not freely chosen one-factorizations.

The replay verifies all **21,000 charts** from all 750 full caps in the explicit [Hoffman–Singleton graph](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v11i1r77), including the rainbow rule. Compare the [exact six-label Pollock–Richelot correspondence](../pollock_ogg_richelot_golden_reduction_20261126/README.md). No claimed bijection sends the fifteen Ogg primes to matchings without a choice of labels and additional structure.

## 2. What the deck preserves and what it forgets

In degree 57 the deck consists of 3,192 rows, with columns indexed by the 1,653 center pairs. Let \(Q\) be its incidence matrix, \(K\) the pair-disjointness matrix, and \(B\) the midpoint adjacency. Pair coverage gives the exact formula
\[
 Q^{\mathsf T}Q=56I+K+B.
\]
Thus even if the rows are unordered, with the center-pair columns still labeled one recovers \(B\), identifies the distinguished rows \(F(p)=\{p\}\cup N_B(p)\), and reads every remote-to-midpoint contact from the other rows.

The real rank is **1,596**. Let \(H\) be the incidence matrix of centers versus pairs. Then \(K=J+I-H^{\mathsf T}H\), while \(H(B+I)=J\) since each \(F(p)\) is a matching. On the 57-dimensional centered image of \(H^{\mathsf T}\), the Gram operator is zero because \(B=-I\) and \(H^{\mathsf T}H=56I\) on this space. On \(\ker H\) it is \(57I+B\), positive definite by the degree-28 bound on \(B\). The constant direction has strictly positive eigenvalue. Consequently the rank is \(1653-57=1596\), numerically equal to the number of matching blocks in the earlier rooted chart but a different linear map. The same calculation in Hoffman–Singleton gives rank 21.

After these contacts are known, write \(C\) for the remote-to-midpoint matrix and \(D\) for the remote adjacency. The off-diagonal Moore equation reads \(CB+DC+C=J\). It determines \(D\) on \(\operatorname{im}C\), and only \(\ker C^{\mathsf T}\) remains; there \(D\) satisfies \(D^2+D=56I\), since its kernel space is centered. Unlike the [49-branch inverse](../moore57_exact_branch_erasure_20261201/README.md), the remote degree is now too large to rule out either sign of that quadratic by maximum degree alone. The deck fully reconstructs the midpoint graph; full remote reconstruction is not asserted.

## 3. The remote layer cannot preserve the small model's bipartite geometry

The remote layer in every one of the 750 replayed Hoffman–Singleton caps is the Heawood incidence graph: 14 vertices, cubic, bipartite, with exactly one common neighbor for each pair on one side, giving the Fano plane. It has no pentagons.

A degree-57 full cap instead leaves \(|R|=3250-58-1653=1539\) vertices, regular of degree 28. Any vector supported on \(R\) with zero sum extends by zero to a centered vector of the ambient Moore graph. Its Rayleigh quotient lies in \([-8,7]\), so these bound the nonconstant spectrum of \(D\); in particular the remote graph is connected and nonbipartite. Much more quantitatively, **every remote vertex lies on 4,142 to 5,609 remote pentagons**.

For a fixed remote vertex the first five local moments of \(D\), orders 0 through 4, are \(1,0,28,0,1540\), since the graph is 28-regular with no triangles or squares. The constant vector contributes \(28^j/1539\) at order \(j\). Test the residual local spectral measure against two nonnegative polynomials on \([-8,7]\):
\[
 (x+8)(47x^2-135x-749)^2,\qquad
 (7-x)(31x^2+135x-382)^2.
\]
The leading terms have opposite signs, so substituting the first five moments bounds the unknown fifth moment by
\[
 \frac{28162130220}{3399651}
 \ \le\ (D^5)_{vv}\ \le\
 \frac{16591281840}{1478979}.
\]
These are about \(8283.8298\) and \(11218.0645\). To reproduce the quadratic choices, minimize the integral of \((x+8)(x^2+a x+b)^2\) over \(a,b\) in the lower certificate, or that of \((7-x)(x^2+a x+b)^2\) in the upper certificate; the two normal equations use only moments of orders at most four. No fifth-moment estimate is used to choose them. A closed walk of length five on a girth-five graph is a pentagon, with two orientations through the chosen vertex, so the moment is even and yields the claimed integer interval. Summing over vertices and dividing by five gives an interval of **1,274,908 to 1,726,450** remote pentagons in total. This separates the two models even before asking whether every 56-cap extends.

Run `node replay.js` for the 21,000 charts, exact Heawood checks, and rational moment certificates. The nonexistence and 56-cap extension problems remain open; the next search would have to use compatibility across many factorization charts, not just recognize the fifteen choices on one six-label restriction.
