# Sharp entropy comparison by rooted arborescence capacity; a balanced quantum version

Ordered cycle 38/223, source 000220 README pinned a9d52cd52f439085d5bcb306a8c318cd258878e9. The source uses spare-copy penalties. Here is an independent local-copy entropy theorem for a graph of comparison ports, including a quantum regime in which negative conditional entropies cannot be silently discarded. Derived from established entropy inequalities, NOT a new inequality beyond strong subadditivity.

Let variables X_v be indexed by finite V, let directed comparison capacity c_uv>=0 cost c_uv H(X_v|X_u), and give root r a nonnegative demand weight w_r (sum W>0). For S nonempty proper write c(δ^-(S)) for total capacity of arcs entering S from its complement, and w(V−S) for the total root weight outside S. Define C*=max_S w(V−S)/c(δ^-(S)), treating 0/0 as zero. If some positive numerator has zero denominator then no finite bound is possible.

**Exact classical coefficient.** For every joint distribution,

sum_r w_r H(X_V|X_r) <= C* sum_(u,v) c_uv H(X_v|X_u),

and no smaller nonnegative constant works. For rational capacities and weights, scale C*c and w to integers. The cut condition says C*c(δ^-(S))>=w(V−S). Add a new super-root with w_r parallel arcs to each r. Every nonempty cut of vertices not containing the super-root has at least W incoming arcs (for V itself exactly W). The Edmonds disjoint arborescence theorem gives W edge-disjoint spanning arborescences from the super-root. Each uses exactly one of its outgoing arcs since there are only W total; dropping those arcs yields w_r spanning arborescences rooted at each r. For any such tree use a parent-before-child order. Entropy chain rule and conditioning reduce entropy give H(X_V|X_r)<=sum_(u→v in tree) H(X_v|X_u). Sum over the packing, then use nonnegativity of classical conditional entropy to include unused capacity. Divide the scaling back. General finite real capacities and weights follow by rational approximation from above (or density of the rational feasible polyhedral cone for the scaled capacities and weights); the inequality is continuous in these linear coefficients.

For sharpness take S attaining C*, give every vertex in S the same fair bit, and every other vertex a constant. Then left side is precisely w(V−S) bits and right comparison sum is c(δ^-(S)) bits. This also witnesses impossibility at a zero incoming capacity. The extremal inequality is therefore not merely a heuristic tree bound.

## Balanced quantum case: equality of port capacity is essential

For von Neumann entropy S, the same parent-order inequality follows from chain rule and strong subadditivity, even though individual conditional entropies may be negative. The classical step of appending unused capacity is INVALID for quantum states. But if the exact capacity equations

C*c(δ^-(v)) = W−w_v   for each vertex v

hold, the packing above uses EVERY comparison arc (each tree contributes one arc incoming at every nonroot vertex). There is no unused conditional entropy. Thus the same inequality and sharp classical witness carry over to arbitrary finite-dimensional quantum states in this balanced case.

In particular let G be a d-regular, d-edge-connected undirected graph on n>=2 vertices and use one arc in each direction of every edge. Take all root demands 1. Since every nontrivial cut has at least d edges, the sharp coefficient is (n−1)/d (attained at singleton cuts). The exact incoming capacity condition holds at every vertex. Hence

sum_v S(X_V|X_v) <= ((n−1)/d) sum_{uv in E(G)} [S(X_u|X_v)+S(X_v|X_u)].

This is sharp over all states (one fair classical bit at a single vertex, constants elsewhere). It is valid for graph states, entangled states and arbitrary mixed states; no assumption of pairwise classicality or physically making spare copies. For pure two-party entanglement the sum on the right can even be negative, and exact capacity balance is what makes the proof legitimate.

For the Petersen graph d=3,n=10 the coefficient is 3. For Hoffman–Singleton d=7,n=50 it is 7. For a hypothetical degree-57 Moore graph n=3250 it is exactly 57. Indeed diameter-two Moore graphs are d-edge-connected; one can use the adjacency polynomial spectral cut bound or the earlier unconditional conditional-on-existence resistance result that fewer than d deletions cannot disconnect. The coefficient d is simply (n−1)/d=d when N=d²+1. The entire family therefore has a sharp **degree-indexed quantum entropy tariff** using only nearest-neighbor conditional entropies. In contrast a single-root classical tariff is 1/d; the single-root quantum statement is not claimed.

## Replay and theorem provenance

Classical directed extremizer verified symbolically on every cut by the single shared bit construction. Exact quantum replay used all labeled regular d-edge-connected comparison graphs on n=2..5 and all graph states on n+1 qubits traced over the final qubit (including entangled mixed states). Graph-state subsystem entropy equals binary rank of its cut adjacency, so comparisons are exact integers. 19 comparison graphs, 430,152 graph-state tests, no violation; one right-hand sum is negative (the two-qubit pure entangled case). This is only a finite consistency check, not the proof.

The packing result used is J. Edmonds, “Edge-disjoint branchings” (Combinatorial Algorithms, 1973); a subsequent primary combinatorial paper by A. Frank [Packing Arborescences](https://www.kurims.kyoto-u.ac.jp/~kenkyubu/bessatsu/open/B23/pdf/B23_001.pdf) states the rooted packing theorem and its generalizations. The quantum tree inequality uses the standard Lieb–Ruskai strong subadditivity of von Neumann entropy. No claiming a new non-Shannon inequality.

## Archive crosswalk
- [March metagraph expander/fiber bundle/quantum-code synthesis](https://github.com/eliottcassidy2000/math/commit/f96cca4733de3f6775545effd32804a40350f9dc) placed quantum and graph structures in one dictionary: now a cut capacity exactly prices classical copying uncertainty.
- [June tree-additive log-H entropy fingerprints](https://github.com/eliottcassidy2000/math/commit/83484e5097d04dc6f13a4e936a4eea3374e7347f): tree decomposition is explicitly the sufficient entropy inequality here, and exact simultaneous branch coverage is needed for quantum signs.
- [Nested Gilbreath erasure checksum entropy](https://github.com/eliottcassidy2000/math/commit/a4c82c975365d602feeff0de5b3a7bf977dd78fe): replaces a grand total of copy errors by named comparison capacity, rather than assuming independent stored checks.
- Peer [degree-57 break-divisor deletion profiles](https://github.com/eliottcassidy2000/abstract-structures/blob/9b3e8f78efc0a2b4994204ad61792b7d3da18ac6/frontier/moore57-break-divisor-deletion-dictionary.md) tracks actual spanning-tree capacities; here directed branchings exactly fill every comparison port on the intact Moore graph. Earlier [resistance deletion fence](https://github.com/eliottcassidy2000/math/commit/1b5ac7f988e083b0182fcc3bc25a57c20b265e9e) concerns a distinct electrical certificate.

Next question: after irregular marked deletion, find a root weighting and comparison capacity that remain balanced while preserving sharp cut feasibility. The resulting entropy theorem would be a precise ledger of which local uncertainty survives; it is unrelated to proving Moore57 exists.
