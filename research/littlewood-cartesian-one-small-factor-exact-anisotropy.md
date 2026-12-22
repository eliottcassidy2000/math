# Exact one-small-factor anisotropy formula at every depth

This solves the infinite families in the peer's [sharp multiplicity threshold](https://github.com/eliottcassidy2000/math/commit/f6c3f9316be171ee85347087e2b28c11f18ef759), and permits heterogeneous large coordinates. Use the complete-coordinate observer model as in [earlier cube tariff](littlewood-cartesian-complete-chart-exact-binary-repair-tariff.md).

Let m≥3, one multiplicity b≥max(1,m−3), and all remaining multiplicities R_i≥m−1 (i=2,...,m). Write P=product R_i. Call the last-height parity bank Good (upward edges with head size congruent to m mod 2). Its weight is explicit as in the peer note. Then **the exact extra saved weight above Good** is

    max(0, (m−1−b) P − (m−2) sum_i P/R_i).

Thus when b=m−2 and all R_i=R, the peer's local flip is *always globally optimal* in this range: the exact gain is R^(m−2)*max(0,R−(m−1)(m−2)). The proof also covers b=m−3, and unequal R_i.

## Proof by an exclusive capacity bank

The edge conflict graph is bipartite, Bad vs Good; a collection of saved edges is feasible iff no selected two-edge directed path occurs. Let T be the set of all m−1 large coordinates, omitting b. The m−1 Bad edges entering T each have weight P. In their conflict graph they see a common Good edge leaving T, capacity bP; the edge from S_i=T\{i} additionally sees all Good edges entering S_i, total capacity (m−2)P/R_i. These additional banks are disjoint across i. Since R_i≥m−1 they cost no more than the P demand of their respective Bad edge.

Reserve all these Good capacities exclusively for Bad edges entering T, then assign each other Bad edge locally to Good outgoing capacity at its own head U. There is enough capacity at every such head:
* If none of its outgoing Good edges were reserved, U≠T and some large coordinate is absent, so sum of outgoing capacity factors ≥ m−1≥|U|, the total incoming Bad demand in units of w(U).
* If an outgoing Good edge was reserved because it enters an S_i, then U⊂T, |U|=m−3, and the outgoing edge adding the exceptional coordinate b is not reserved. Its capacity alone is at least |U|w(U).
* No other Bad head loses capacity to the reserve: the common reserved edge leaves only T.

These allocations do not overlap, since each Good edge has one tail and we used only its outgoing capacity at that tail for the other Bad heads. The reserved capacities now provide maximum possible match to the T demands: spend the individual banks first and then the common outgoing capacity. Total unmet demand is exactly the displayed expression. Conversely the subset of all m−1 Bad edges entering T has exactly this Hall deficiency, so the bipartite conflict graph's maximum capacitated flow cannot do better. Weighted independent set duality proves exactness.

Example m=5, b=2, R_i=(8,9,10,11): P=7920; excess=5694. At b=3 with the same large multiplicities it is zero. For heterogeneous (20,21,22,23), b=3 gives 93582. These follow from the same all-order formula, rather than a height-path guess.

Independent exact max-flow replay tested 180 generated profiles at m=3..8 with b≥max(1,m−3), R_i≥m−1, no counterexample. The general proof needs neither those finite tests nor equality of the large multiplicities.

The archive analogy is a *named reserve*: [shared seam exact Perron cap](paley-nine-petersen-seam-and-vertex-degree-laws.md), [weighted Ferrers prime-core tariff](littlewood-erdos151-ferrers-even-all-order-sharp-phi-amgm.md), and [odd-prime cube symmetry](shannon-odd-prime-directed-cube-hamiltonian-symmetry-theorem.md). Here the precise reserved capacities make the local-obstruction and global certificate meet. This does not yet settle the more general multiple small-factor case or the physical CRT-cycle repair.
