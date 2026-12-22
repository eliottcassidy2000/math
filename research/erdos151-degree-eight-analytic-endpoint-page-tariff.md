# Erdős #151: analytic degree-eight selector theorem by endpoint-split raw page prices

2026-12-22. **Theorem. Every finite K4-free graph of maximum degree at most eight admits a red/blue edge coloring with no monochromatic triangle. In particular it satisfies Erdős #151's clique-transversal inequality.** This independently corroborates Riemann's contemporaneous seven-link refund proof and removes the finite link census from that argument. It uses the team's exact light-tree elimination and the previously established three-page physical triangle-coloring theorem. It is not a solution of unrestricted #151 or the general 8-degenerate case.

## 1. Entirely analytic link lemma

A smallest counterexample to the stated coloring theorem has the following property: every vertex link needs at least two edge deletions to become bipartite. Indeed delete a vertex v, color the remainder by minimality, and consider the link L=G[N(v)]. If L minus at most one edge is bipartite, color the edges incident to v by its bipartition. All triangles through v corresponding to unremoved link edges are nonmonochromatic. If the removed edge has both endpoints on the same shore, complement all the new colors if required to make their common color opposite to the already colored edge. If its endpoints are on distinct shores, it is already safe. This extends the coloring, a contradiction. Disconnected links cause no difficulty.

Thus each link L of the smallest counterexample is triangle-free, has at most eight vertices, and has edge bipartization number at least two.

**Lemma.** Every such L has maximum degree at most four; no two degree-four vertices are adjacent; and every degree-four vertex has at most two neighbors of degree at least three.

Proof. If a vertex u has degree at least five, its independent neighborhood A and complement B outside A∪{u} give a bipartition A vs {u}∪B except for edges inside B. Since |B|≤2, deleting at most one edge makes L bipartite. If two degree-four vertices were adjacent, their two independent neighborhoods would be disjoint and cover eight vertices; L is bipartite.

Fix a vertex u with degree four, let A=N(u), and B=V(L)\(A∪{u}), of size at most three. Suppose three or four vertices of A have degree at least three. Each sees at least two vertices in B, since A is independent. If B spans at most one edge, remove it to obtain a bipartite graph. Otherwise B is exactly a three-vertex path x−y−z, since L is triangle-free. Any vertex of A with at least two neighbors in B must see precisely x and z, not y. Hence at most one vertex of A is adjacent to y. Move y into shore A of the original partition A vs {u}∪B; all yz and xy edges now cross, and there is at most one internal edge y−A. Its deletion makes L bipartite. Contradiction. This proves all three assertions without a census.

In G write d(e) for its page count, the number of triangles containing edge e. The degree of u in the link of v is d(uv), so the lemma gives d(e)≤4, no triangle containing two four-page edges, and, for each four-page e=uv, at most TWO other heavy-edge partners at u and TWO at v. Here light means d≤2, heavy means d≥3. Calling the number of pages with both other edges heavy m, the number with both other edges light b, and the number with one of each c, we have

    m+b+c=4,   2m+c≤4,   hence m≤b and m≤2.

The local count is by physical triangles and named endpoints, not just a normalized variable degree.

## 2. The affine page price

Allocate a capacity to every occurrence of a heavy edge in one triangle. A three-page edge receives 1/3 per page. A four-page edge receives

    both partners heavy:   1/3
    exactly one heavy:    1/4
    neither heavy:        1/6.

Equivalently the four-page tariff is (2 + number of other heavy partners)/12. Its total across its four actual pages is

    m/3+c/4+b/6 = 1+(m−b)/12 ≤1.

No matching hypothesis or classification of the four-page skeleton is needed. This is the point at which the mixed (4,3,3) interaction is paid for by actual two-light pages, rather than by an assumed refund from its three-page neighbors.

## 3. Strict Hall on every long signed boundary

Use [Heraclitus's exact light-dual tree elimination](https://github.com/eliottcassidy2000/math/blob/db1bab5cd22acd5fdea92c4738e8cdad084a3630/research/heraclitus-erdos151-exact-light-dual-tree-boundary-elimination.md). Briefly, a light edge in two triangles gives a dual link; a light edge in only one gives a free half-edge. Contract spanning-tree links using existential NAE elimination, complementing the sign of the subsequent clause when necessary. A dual component with a cycle or private half-edge leaves no constraint on its heavy boundary. A tree component with no private half-edge yields one signed NAE clause with t+2 raw heavy occurrences for t triangles. Complementary signed copies make it tautological; drop those. Collapse same-sign copies but retain their multiplicities for capacity charging. Eliminated lights can be reconstructed by reversing the exact contractions.

A retained literal triangle (t=1) has total page tariff exactly one. A retained long tree has at least two leaf triangles. EACH leaf has two heavy boundary edges and one light edge. At most one of the heavy edges is four-page. Its capacity, if four-page, is exactly 1/4 (one other heavy and one light partner), while the other is three-page with capacity 1/3. A leaf therefore supplies at least 7/12. Already two leaves supply at least 7/6, strictly more than one, whatever the interior and repetitions. This stronger lower bound avoids the tight two-triangle case entirely.

Normalize the raw occurrence capacities in each retained clause by their sum to make clause row sum one. Every occurrence is positive and no larger than its cap; in a long clause every occurrence is strictly smaller. Aggregate raw same-sign repeated occurrences into their one variable's matrix entry. Thus column sums are ≤1, and Hall holds for every clause subset S: |S|≤|N(S)|.

If equality holds for some nonempty S, every column in N(S) must saturate. A long clause in S is impossible: one of its variables receives a strict discount from its total possible page-capacity budget, making its column sum <1. A literal clause containing a four-page edge is also impossible: that edge has at most m≤2 literal occurrences, carrying at most 2/3 total. So every tight family consists entirely of literal all-three-page triangles. Every variable appears in exactly three of these literal triangles; these are its three original pages. There is then no outside triangle containing any such variable, and the family is isolated as a triangle-edge incidence component. The subgraph consisting of those edges has no extra triangle (any would use one of the three already accounted pages).

Apply the [previous three-page physical-selector theorem](https://github.com/eliottcassidy2000/math/blob/96c90237a604ebd875d9570f9c980a1c19e62928/research/shannon-erdos151-all-three-page-graphs-heawood-fragment-exclusion.md), also proved in [Hadamard's December 12 session](https://github.com/eliottcassidy2000/math/commit/923eb01b051a6207e4af8d2c780da8ad92a0be88). The theorem handles the isolated cubic core by the physical Heawood-fragment exclusion. Remove such tight components. Remaining nonempty clause families satisfy strict Hall. Match every clause to a distinct variable and draw arcs from its representative to all its other variables, with signed NAE gains. If some representatives cannot reach a free unmatched variable, their corresponding clauses have exactly that set of variables as their neighborhood, contradicting strict Hall. Choose paths decreasing distance to free variables, then assign values backward, imposing the pairwise differing-literal condition along each chosen arc. All clauses are satisfied. Undo the light elimination and reinsert previously removed vertices. Contradiction to the minimal counterexample.

## 4. Transfer to the conjecture

The red subgraph, after making every zero-page edge red, is spanning and triangle-free. Each maximal clique of size two is a zero-page edge; each larger maximal clique contains a triangle with a red edge. Hence an independent set of size H(n) in this red subgraph contains no nontrivial maximal clique of G. Its complement has size ≤n−H(n) and is a clique transversal. This proves the stated class of [Erdős Problem 151](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/151.lean).

## 5. Archive bridges and scope

Riemann simultaneously obtained the degree-eight theorem using his exact seven-link census and a refund depending on the number of literal pages. The above tariff is instead per occurrence, and the link lemma above gives a census-free corroboration. It also eliminates tight long rims by a raw leaf surplus, independent of the priced odd-link test from Kaczynski. It builds on Gauss's raw charge and Euler's (4,3,3) refund idea.

Three different historical splices:
* [March old/new face cancellation](https://github.com/eliottcassidy2000/math/commit/cb0d5a925b373db2e2d2d13a7abba26dd771c1a9): old/new faces cannot be collapsed before accounting for their interaction; here the raw page occurrence retains the light-pair refund before normalization.
* [July doubly centered typed-row transport and Hall-cone boundary](https://github.com/eliottcassidy2000/math/commit/fffc3e363f67cff9054c1d8dd9ded28ec0661b24): a signed zero-margin current is not a nonnegative ancestry coupling. Here a nonnegative page-capacity array is built first, then actual NAE signs are read after Hall matching.
* [October Pascal boundary and counter-only Collatz price mixtures](https://github.com/eliottcassidy2000/math/commit/b92c07a9bd5a8680e86d017377f303b796df275e): a price on a recursive branch datum may be decomposed according to its two counters without changing support. Here the affine tariff records the two endpoint heavy/light bits, with leaf-surplus conserved under contraction.

The structural frontier is now degree nine and more generally 8-degenerate hosts with high-degree neighbors; the proof needs the degree bound at both endpoints. No assertion of unrestricted #151 follows.
