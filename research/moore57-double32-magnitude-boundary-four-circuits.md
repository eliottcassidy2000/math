# Four-divisible boundary circuits in the double-32 magnitude lift

This is a conditional filter for the connected 32-vertex cubic deficiency component in the six-six simple-sign branch, not a Moore-57 obstruction for all signatures. Use the notation and exact local equations of the [cycle lift](https://github.com/eliottcassidy2000/math/blob/e91c1a82a78d90c45aa54c2216e2b0f506ad353d/research/moore57-double32-binary-kernel-cycle-lift.md), with sign s, magnitude bit m, retained edges C containing the degree-two cycles and remaining edges R, and exceptional set E.

## Boundary edges form a named path/circuit test

On a retained cycle, select just the C-edges across which m flips. Each boundary vertex meets exactly one such C-edge: an isolated single-bit run is impossible. Its unique R-edge flips m too. At a regular interior vertex neither kind of edge flips m. Make a subgraph by taking all m-flipping edges (allow edges entirely inside E as well). At a regular site, its degree is zero or two, and in the latter case it has one selected C-edge and one selected R-edge.

Cut this subgraph at E. Its pieces are alternating circuits avoiding E, and alternating paths whose ends are in E, including direct E-to-E edges. This is a pairing of half-edges at E; the vertices in E themselves need not form a matching.

* An alternating circuit with k edges of each type has sign transport λ^k(-λ)^k=(-1)^k. Hence k is even and the circuit length is **divisible by four**. This applies to both eigenvalues. In particular, a six-edge alternating boundary circuit fails even though every vertex has the correct local alternation and the magnitude bit returns to itself.
* An exceptional-to-exceptional path has k C-edges and k+1 R-edges. It must join **opposite magnitude bits** (odd length); its sign transport is (-1)^(k+1) λ. This also excludes paths returning to the same exceptional vertex. At a hot exceptional vertex all three incident edges flip m, while at a cold exceptional vertex exactly one does. Thus the path pairing gives 3|E_hot|=|E_cold|, and the equality holds separately within each component of the m-flipping subgraph.

One can test a prospective set of run interfaces and the named missing-match edges without trying the two global choices of m on each alternating component. This is a support-level test when the signs have not yet been fitted, and a way to propagate/check marked signs when they have. It is not sufficient for the remaining quartet, fiber, and triple-partition tests.

## Saturation disconnects the named shore

Write l for the hot count and e for |E|. Each exceptional closed star contains precisely three cold sites. Double-counting their incidences gives

    4(32-l) - 3e = sum over regular v of |N[v] ∩ {cold sites}|.

At saturation, no regular closed star contains a cold site. Every cold vertex and all its neighbors are therefore exceptional. Every hot exceptional vertex has only cold neighbors by the exactly-one condition, so it too has all its neighbors in E. Thus E is a union of whole components. The 32-shore is a single connected cubic component with E proper in either saturation case, so **e=16 is impossible at λ=−1 (l=20)** and **e=24 is impossible at λ=+1 (l=14)**. Since e is divisible by 4, the respective bounds tighten to **12 and 20**.

If connectedness is dropped, a saturated exceptional component consists of cold induced cycles and hot vertices with three cold neighbors, each cold vertex assigned to exactly one hot neighbor. Its hot vertices form an efficient dominating set (disjoint closed stars covering the component). At λ=−1 all its R-edges preserve s, so the component has constant residue sign. At λ=+1 they reverse s, so the component is bipartite. Each bipartition class then has one hot entry per four vertices: for class sizes N on each side, hot counts a,b solve a+3b=b+3a=N. Such a component has size divisible by eight.

Archive transfers: [named projective anti-incidence](https://github.com/eliottcassidy2000/abstract-structures/blob/5e515eaeb43b780b6f5a517729e0bb3acb0361aa/concepts/guarded-computation/named-seams-resolutions-and-neutral-guard-fibers.md) keeps the actual seam matching; the [dyadic quadratic arrow ladder](https://github.com/eliottcassidy2000/absolute-shtuka/blob/df79e8e81e058cf6ee21ccfdb6051265559e3dff/sources/project03-dyadic-quadratic-uniformizer-depth-object-arrow-ladder.md) separates returning object data from returning transport; the [folded-wall prime controls](https://github.com/eliottcassidy2000/math/blob/d49a906fdd542396d63e357063b036cf643b8d05/research/gilbreath-collar-sharp-boundary-read-and-consecutive-prime-holes.md) illustrate why exact boundary labels can survive matching coarse diagnostics. These are analogies, not identifications.
