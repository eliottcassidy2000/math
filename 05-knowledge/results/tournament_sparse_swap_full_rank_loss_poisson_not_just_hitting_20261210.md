# Sparse swap recovery has a Poisson rank defect, not just a Poisson obstruction count

December 10, 2026. Combines the [exact sparse hitting-time theorem](tournament_sparse_swap_lattice_exact_hitting_time_linked_core_20261210.md) with Euler's Hall-coordinate argument for several damaged stars on a virtual clique core. At fixed swap order, the sparse window has exactly one rational mode missing per deficient vertex, and no hidden mixtures of those modes. This sharply contrasts with the much larger single-star defect on a tight dense board.

Fix \(r\ge1\) and
\[
 p=\frac{\log n+(r-1)\log\log n+c}{n}
\]
for fixed \(c\in\mathbb R\). Let \(D_r(G)\) be the integral span of allowed matching wedges for \(G\sim G(n,p)\). With probability \(1-o(1)\), its rational codimension in the full root exterior space is **exactly**
\[
 Z_n=\#\{v:\deg_G(v)<r\},
\]
and the same codimension holds over every odd prime simultaneously. Hence it converges to \(\mathrm{Poisson}(e^{-c}/(r-1)!)\), not merely in the probability of having no defect. There is a basis of annihilating functionals given by one named exterior coordinate per deficient vertex: its closed neighborhood, indexed in root coordinates anchored away from all low neighborhoods. The quotient has no odd-primary torsion on this high-probability event. This statement does not identify the remaining binary invariant factors.

## A deterministic Hall model and its transfer

Take a graph with a core \(C\) of at least \(2r\) vertices, every pair of which is virtually allowed, and an independent set \(L\) of marked outside vertices with arbitrary edges to the core. Choose a core anchor \(a\) with no marked neighbor. Use the anchored exterior basis \(f_i=e_i-e_a\). Write an \(r\)-index as \(I\cup J\), with \(I\subseteq L,\ J\subseteq C\setminus\{a\}\). In the virtual model the allowed span over \(\mathbb Q\), or over any odd-prime field, is exactly the coordinate span of the indices for which \(I\) can be matched to distinct vertices of \(C\setminus J\). Here the virtual unmarked order-\(s\) root span is full over each such field by the [all-order disjoint-swap theorem](tournament_all_order_divided_contraction_smith_and_pascal_gluing_20261210.md).

The necessity follows by expanding a matching wedge: each selected marked vertex \(v\in I\) uses one actual edge to a distinct core label outside \(J\), since that matching factor can supply only its marked endpoint to this coordinate. For sufficiency choose compatible partners for all \(I\). Avoid these partners in the core, retaining the anchor; there is still room for order \(r-|I|\) disjoint swaps and for all of \(J\). Synthesize the unmarked wedge \(f_J\) in that core and wedge it with the marked-neighbor edge factors. Its leading term is \(f_I\wedge f_J\), with all other terms having fewer marked vertices. All these other coordinates pass Hall by necessity, so induction on \(|I|\) removes them. This proves the exact span, including possible overlaps of neighborhoods.

If the actual core has connectivity at least \(12r\), the virtual and actual integral spans agree: keep the marked edges, reserve their core endpoints, and use mutually disjoint linked core paths for every virtual core factor. Expanding the differences along these paths is integral and preserves disjointness. This is the same transfer as in the sparse hitting-time proof; it does not require the marked vertices to have degree at least \(r\).

## In the random window the Hall losses are singletons

Let \(L\) be the vertices with degree below a fixed large \(D>12r+12\). As in the sparse hitting-time proof, with high probability \(L\) has polylogarithmic size, its vertices have pairwise distance greater than 2, and the complementary core has vertex connectivity at least \(12r\). Hence the neighborhoods of the marked vertices are disjoint and there exists a core anchor outside their union (the union is polylogarithmically small). With disjoint neighborhoods, the Hall condition above holds precisely when each marked vertex in \(I\) has at least one neighbor outside \(J\). Thus a missing index is exactly an \(r\)-subset containing the entire closed neighborhood of some marked vertex of degree below \(r\).

At this \(p\) the expected number of vertices of degree at most \(r-2\) is \(O(1/\log n)\) (zero for \(r=1\)); this follows from the elementary binomial mass formula. Therefore with high probability each deficient vertex has degree exactly \(r-1\). Its closed neighborhood already has size \(r\), so it contributes exactly one missing basis coordinate. Those coordinates are distinct, since the marked closed neighborhoods are disjoint. The exact span formula shows there are no other rank losses over the rationals or any odd-prime field. Finally the low-degree factorial moments from the sparse hitting-time proof give the asserted Poisson limit. The equality of ranks across all odd characteristics rules out odd-primary torsion, not merely on a list of tested primes.
