# Exact cone metagraph geodesics: arbitrary endpoint palettes and protected arcs

2026-12-22. Extend Riemann's sink-to-source feedback-arc cost to EVERY pair of legal orientations on a cone, even when the original and final base orientations differ and some edges are permanently protected. This is an exact legal single-edge reconfiguration theorem, not a statement about the minimum simultaneous repair or unrestricted Erdős #151.

Let H be a finite triangle-free graph, and G the cone adding a vertex c adjacent to every base vertex. An orientation is legal if it has no directed triangle; all triangles are cone triangles. If H is bipartite, the tripartition {c}, A, B converts this exact orientation model to NAE edge palettes by choosing cyclic directions on the three part-pairs. No directed triangle is then exactly no monochromatic triangle under the correspondingly named edge bits. For a nonbipartite triangle-free H we claim only the orientation version.

Assign nonnegative weights to flips. Let O_0,O_1 be arbitrary legal initial and final orientations, with S_i={v:c->v in O_i}. Define U=S_1 minus S_0 (spokes entering the outgoing cut), D=S_0 minus S_1 (spokes leaving it). Frozen base arcs for the comparison are those with identical directions in O_0,O_1; denote their induced subgraphs on U and D by H_U,H_D. Here frozen in the endpoint comparison does NOT yet mean prohibited from temporary reversal.

Let F be a set of permanently protected base edges (necessarily same direction at both endpoints); optionally protect unchanging spokes too. For a directed weighted graph K, write fas_F(K) for the least total weight of a feedback arc set avoiding F, infinity if none. Equivalently minimum over orders of weight of forward arcs in K, disallowing any forward protected arc. Using backward instead gives the same minimum by reversing orders.

**Theorem.** The shortest legal weighted single-edge-flip distance is

    d(O_0,O_1) = weighted Hamming(O_0,O_1)
                 + 2 fas_F(H_U) + 2 fas_F(H_D).

In particular a legal path exists iff both directed subgraphs of protected arcs in H_U,H_D are acyclic (because they then admit a compatible total order; nonprotected edges may be temporarily reversed). If a protected edge differs between endpoints, no path exists trivially. Every optimal weight can be achieved by a path reversing each differing edge exactly once and each selected detour base edge exactly twice. No spoke ever needs to reverse twice, and temporary arcs are confined to the two induced same-direction cohorts U,D.

## Lower bound: first spoke reversals

Every differing edge must be flipped at least once. Consider the order of first reversals of the spokes of U in any legal path, even if the path also reverses stable spokes or reverses other spokes repeatedly. For an unchanged base arc u->v with u preceding v, immediately after the first reversal at u, we have c->u and v->c; the old arc would yield the directed triangle c->u->v->c. Thus that base arc must already be reversed and eventually restored. These forward arcs form a feedback arc set, since removing them leaves every surviving arc backward in the first-reversal order. Protected arcs cannot be among them. The same argument for D uses the opposite ordering condition: if u is flipped to inward before v, the arc v->u would be illegal, so the necessary detours are the backward arcs in D's first-reversal order. Their minimum weight is again fas_F(H_D). Cohort edge sets are disjoint, and their arcs are unchanged between endpoints, so neither penalty duplicates the mandatory Hamming cost. This proves the lower bound and obstruction condition.

## Upper bound: schedule each base edge in its own equal-status window

Choose orders on U and D attaining the two feedback optima in the appropriate forward/backward convention. Flip the U spokes first, in order, then D in order. Stable spokes are never flipped. For a base edge xy, its only triangle constraint is as follows: whenever the spoke statuses at x,y differ, the arc must point from the inward-spoke vertex to the outward-spoke vertex; whenever the statuses agree, either arc is legal. Base edges can therefore be scheduled independently during the equal-status windows:

1. Both endpoints in the same changing cohort U or D. Initially and finally their statuses agree, and between their two spoke flips the arc is forced in a single direction. If the base edge differs at the endpoints, exactly one of its initial/final directions is that forced direction. Flip the base arc once before the first or after the second spoke, as appropriate. If the base edge is unchanged, either its old direction is forced (no action) or it lies in the selected feedback set (reverse before the first spoke and restore after the second).
2. Endpoints in opposite changing cohorts. They begin with opposite statuses and finish with opposite statuses exchanged, so legality forces their base direction to differ. Between the first and second spoke changes they have equal status. Reverse the arc once in that interval. There is no extra penalty.
3. Exactly one changing endpoint. Exactly one of initial/final spoke configurations has equal statuses; the other fixes the base direction. If the edge changes, flip it during the equal-status side. Otherwise it needs no action.
4. Neither endpoint changes. If their statuses differ the base edge cannot differ. Otherwise any required flip is free of triangle constraints and can be placed anywhere.

Each scheduled base-edge reversal takes place while its cone triangle is automatically legal. Because H is triangle-free, there are no further triangles among base edges. Thus all scheduled base flips between successive spoke flips can be performed in arbitrary order, preserving legality at each intermediate state. The chosen spoke orders also preserve all cone triangles by the direction requirements. Protected arcs never occur among the detour sets and never need mandatory reversal. This attains the claimed distance.

## Consequences

- If the base orientation is identical at the two endpoints, the U and D cohorts have no base edges between them: such an edge would need opposite directions at the legal endpoints. The formula becomes Hamming plus two independent feedback costs even for incomparable initial/final cuts.
- For initial sink and final source with identical base, U is all of V(H) and D empty, recovering Riemann's cone cost.
- If H induced on both same-direction cohorts is acyclic after retaining only the unchanged arcs, Hamming itself is the exact legal reconfiguration distance, regardless of cyclic patterns in the rest of H.
- Fixed other apex spokes can implement permanent arc locks: in a graph consisting of a triangle-free base and independent apex vertices, keep every other apex's incident edges fixed (they need not be universal). Each such apex imposes a fixed orientation on a base edge precisely when its two spokes exist and have opposite statuses. Because both endpoints are legal, these requirements are consistent. They simply add those base edges to F. The theorem applies within the subspace moving only c-spokes and base edges, provided c is universal. This gives a precise obstruction when one tries to perform a center repair while preserving the phases of all other centers. It does not claim a shortest path when other apex spokes are allowed to move.

## Small exact checks

Unweighted exhaustive legal-state BFS on the complete bipartite bases K2,2 and K2,3 independently verified the formula on all 6,724 and 142,884 ordered endpoint pairs, respectively (82 and 378 legal states), zero discrepancies. Maximum distances 8 and 11 respectively. These checks use no frozen base locks; the locked-arc extension follows directly from the proof. To reproduce, encode n spoke bits followed by |E(H)| base direction bits. For edge i<j with direction bit 1 meaning i->j, the state is illegal exactly when spoke bits differ and direction bit equals spoke bit i. Run BFS flipping one bit at a time within legal states. For each pair independently enumerate orders on U,D, count unchanged forward arcs to compute each min FAS, then compare with Hamming plus doubled penalty. The proof covers arbitrary nonnegative edge weights.

## Historical mechanisms

- [March S34 acyclic simplex complex](https://github.com/eliottcassidy2000/math/commit/92427fc1034e0f7815bcf23baa80f2be2c83894a): the actual acyclic arc subset, rather than a scalar cycle count, is a combinatorial object. Here it is precisely the set that can be left unreversed while a named cohort sweeps.
- [July THM-918 coning tower and sink/source mirrors](https://github.com/eliottcassidy2000/math/commit/a07beb5d99f54cc9d35bc1b203bfd4392cc11b1e): coning may hide an interior invariant even when the named deletion card retains it. Here an arbitrary pair of partial apex cuts separates the hidden base into two directional cohorts and a mandatory-change register.
- [March S171 recursive metagraph source/sink fibers](https://github.com/eliottcassidy2000/math/commit/7a03dac6e09519198d0790aad322ece2d67cbc71): retain the base and actual boundary wiring when moving in the larger family. Here the boundary moves give an exact weighted distance on the marked base, not the unmarked isomorphism quotient.

This separates the final repair Hamming price from legal reconfiguration detours, and makes the role of protected exterior edges explicit. It is not a proof that all #151 frozen repairs have a legal path in an arbitrary host containing exterior triangles.
