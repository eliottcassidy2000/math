# Triple-prime dial gluing: exact layered cactus matching and the Platonic surface law

2026-12-23. Follow the [two-primes-per-dial exact nerve law](https://github.com/eliottcassidy2000/math/commit/6b8e536e7135efdc8288fdf696a99d575f2850c8), [sparse CRT criterion](https://github.com/eliottcassidy2000/math/commit/90ea1bd3fd61f13bd18d8c9ab9e4234ab767cc14), and concurrent weighted matroid-parity theorem. The new result computes the exact **unit-cost** optimum with an ordinary matching (no linear matroid parity algorithm) on a class permitting three prime incidences per dial, arbitrary prime powers, singular surface links, and arbitrary shore sizes.

## 1. Cactus-layer theorem

Let dial i have prime valuation vector v_i. A bank is valid iff the induced graph on every nonempty V_(p,h)={i:v_i(p)>=h} is connected. Assume no physical pair shares three or more primes. A double pair shares exactly two primes, and a private pair shares exactly one. Disjoint support pairs are never useful. Let E_2 be the set of double pairs.

For each prime p and each distinct positive valuation h, form a layer graph on exact-h vertices and, if nonempty, ONE supervertex for all strictly higher vertices. Every physical pair with minimum p-valuation h gives an edge in this graph, with parallel edges retained. Denote the subgraph consisting ONLY of double pairs by C_(p,h), retaining isolated vertices. Let c_(p,h) be its component count. Assume every C_(p,h) is a cactus multigraph: distinct simple cycles (including 2-cycles of parallel edges) are edge-disjoint and meet in at most one vertex.

Make a graph J whose vertices are the named simple cycles of all C_(p,h). Each double pair e appears in exactly two layers, one for each common prime. If e is on a cycle in both, put an edge in J joining those two named cycles. Retain parallel edges if any. Then

    E_min = |E_2| + sum_(p,h)(c_(p,h)-1) - nu(J),

where nu denotes maximum ordinary matching size.

### Proof

The bank spans every layer iff it connects all valuation shores. Descend through the distinct positive heights for each prime: the strictly higher sites are already connected, so connectivity after contraction is exactly the next shore condition. Conversely a connected shore projects to a connected graph on the corresponding contracted layer.

Start by buying every double pair. For each layer, connect its c components with c-1 private pairs. Such pairs always exist between different components: choose representatives of the contracted vertices, taking an actual higher-valuation representative for the supervertex. Full potential edge availability comes from the common prime p. If a pair joining two components were double, it would already join those components in C, contradiction. A private pair belongs to only one layer globally. Thus the baseline b=|E_2|+sum(c-1) is achievable.

For an arbitrary bank let R be its omitted double pairs. In each layer, delete the corresponding edges R_L from C_L. In a cactus, each removed edge kills at most one cycle, and each touched cycle dies exactly once. Euler's graph formula implies exactly

    c(C_L-R_L)-c(C_L)=|R_L|-#cycles touched by R_L.

At least c(C_L-R_L)-1 private pairs must be purchased in that layer. Summing, every physical e in R is charged in two layers. The bank cost is therefore at least b+|R|-#named cycles touched. Any omitted edge touching at most one cycle can be removed from R without decreasing #cycles touched minus |R|. The remaining omitted edges are a subset of J. In any nonempty connected component of its edge-induced subgraph, vertex count minus edge count is at most one, and one selected edge from each such component is a matching. Hence #cycles touched minus |R|<=nu(J).

Conversely omit the double pairs corresponding to a maximum matching of J. In every layer each omitted edge lies on a separate cactus cycle. All layer components remain connected, even if several of their cycles share a cut vertex. The same baseline private connectors still work, saving one pair per matching edge. This proves equality and gives a direct construction.

## 2. An automatic geometric regime at arbitrary heights

Assume each dial carries at most three distinct primes, each unordered prime pair belongs to at most two dials, and no two dials share all three prime names. Then every C_(p,h) satisfies the cactus hypothesis. Before valuation contraction the p-double-edge graph has max degree two: for a dial with prime p, each of its at most two other prime names can identify at most one other dial sharing that pair. At a layer, every exact-h vertex still has degree <=2 counting parallel edges. Only the supervertex can have higher degree. Consequently two simple cycles cannot meet at any exact-h vertex, and can share only the supervertex. This proves the requisite cactus property, without assuming that upper valuation sets were connected in the original uncontracted link cycle.

This is not the same restriction as "two common primes" in the general matroid-parity theorem; the cactus theorem is a closed count and an ordinary matching realization on a more structured unit-cost subclass. The argument itself applies to any number of prime names per dial if the two-common-prime and layered cactus hypotheses hold.

## 3. The surface formula, including a 24/12 double cover

Take a finite simplicial triangulated closed surface (or surface with boundary). Give each surface vertex a distinct prime, and each face its squarefree product of three vertex primes. Dials correspond to faces. Double pairs correspond exactly to interior edges of the surface shared by two faces. At squarefree height one, the double-edge graph in a prime shore is the dual link of that vertex: a cycle for an interior vertex, a path for a boundary vertex. For a connected link c=1. J is precisely the primal graph induced on interior vertices, using interior edges whose endpoints are both interior.

Thus

    closed surface:  E_min=E(surface)-nu(primal graph);
    with boundary:   E_min=E_interior(surface)-nu(induced interior-vertex graph).

With disconnected links the earlier c-1 term and named cycles still apply; the formula does not assume a manifold as long as the local cactus condition is verified.

At the three standard spheres:
- tetrahedron, E=6 and perfect matching size2: exactly 4 tested pairs (a 4-cycle of the face-dual K4).
- octahedron, E=12 and perfect matching size3: exactly 9.
- icosahedron, E=30 and perfect matching size6: exactly 24. For a concrete perfect matching, match the two polar vertices to one upper and one lower pentagon vertex; on each remaining four-vertex ring path use two consecutive pairs.

The 6-vertex projective triangulation with faces 123,124,135,146,156,236,245,256,345,346 has every prime pair in exactly two faces and all vertex links cycles of length five. Its primal graph is K6 and its face-dual is the Petersen map (the antipodal icosahedral quotient). Thus the ten-dial quotient has exact budget 15-3=12, precisely half the 24 on its icosahedral two-sheet cover. Here 24/12 is an actual shared-edge and matching calculation, not numerical coincidence.

Arbitrary positive valuations on these same face supports are covered by sections 1-2; the relevant matching graph is now the **named valuation-layer cycles**, not necessarily the primal surface graph. For example 128 tetrahedral valuation fixtures with entries 1..3 produced optima 4 in 117 cases and 5 in 11, so the naive squarefree formula need not persist.

## 4. Finite audit

1,000 random squarefree supports on 3..6 dials with at most three primes per dial and pair occurrence at most two matched exhaustive testing over every admissible physical pair subset; 11 had at least one link cycle. Additional 1,200 valuation instances with positive exponents 1..3, 45 with layer cycles and 5 with cycle-to-cycle matches, and 128 tetrahedral fixtures, matched exhaustive connectivity tests on all threshold shores. Built each layer by exact-height vertices and the higher supervertex, detected cactus cycles as tree-path-plus-rejected-edge cycles in an ordinary forest, and brute-forced ordinary matchings. Proof is not restricted to these small tests.

## Archive and peer breadth

- [Literal Platonic flat patches and Petersen curvature defects](https://github.com/eliottcassidy2000/math/blob/38dbdb8cd157573346fd56655e5669ed40483403/research/platonic-flat-grid-refinement-and-petersen-curvature-defects.md): actual spherical refinement and antipodal projective quotient, not just scalar counts. The new prime-shore connectivity constraints live on those face incidence maps.
- [Surface-visible rainbow cycle packing](https://github.com/eliottcassidy2000/math/blob/38dbdb8cd157573346fd56655e5669ed40483403/research/erdos-gilbreath-surface-visible-rainbow-cycle-packing.md): the same face incidence geometry formerly yielded a dual cycle packing. Here the local cycles are vertex links, and the admissible simultaneous deletions are a *primal matching* instead.
- [Erdős151 Rado odd-block forest](https://github.com/eliottcassidy2000/math/blob/38dbdb8cd157573346fd56655e5669ed40483403/research/cauchy-erdos151-rado-odd-block-forest-and-ramsey-deficit.md): independent odd-block choices survive shared cut vertices. The layer cactus similarly charges each named cycle exactly once, which makes an ordinary matching possible after contraction.
- Peer dual-matroid parity theorem gives the more general weighted polynomial case for any pair with at most two common primes. The triple-site-shore NP-hard construction uses three common primes for a physical pair. These are distinct from triple *dial membership*, which is harmless in the present geometric class. No new Erdős151 proof or complexity separation is asserted.
