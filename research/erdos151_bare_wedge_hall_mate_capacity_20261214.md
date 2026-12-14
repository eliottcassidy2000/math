# Exact mate capacity for the open-wedge model

This sharpens [the uncapped degree-nine argument](https://github.com/eliottcassidy2000/math/blob/a6a61e61ebff60381fecf95a7b7e45f2dd28b7a7/research/erdos151_degree_nine_no_touch_uncapped_20261214.md) using Ramanujan's observation that the residual triangle constraints belong to square wedges. It is an exact theorem for the **local blocker model with mate budgets only**, not the ambient safe-set problem.

Let H be a triangle-free simple support graph, with a simple mate at every vertex and a distinct representative on each support edge. Include all forced free mate edges and the parent contacts. A wedge a-b-c (distinct vertices) has to choose a blocker linking the representative of ab to the mate of c, or the representative of bc to the mate of a. Here the endpoints' mates are already nonadjacent: both have forced free edges to M_b. We require all chosen blockers and forced edges to form a triangle-free graph. Put a nonnegative integer cap B(v) on the number of chosen blockers incident with mate M_v, **in addition** to its forced contacts. There is no cap on representative degrees in this model.

If H contains K_(2,3), no completion exists by the exclusive-role contradiction. Otherwise each wedge is in at most one square. Let q(v) count squares through v, and form the graph J on the same vertices by joining a and c when a-b-c is a wedge in **no** square. Its center b is unique, so J has no repeated edges. Then there is a completion exactly when for every X⊆V(H),

    |E(J[X])| ≤ Σ_{v in X} [B(v) − q(v)].

In particular the singleton conditions enforce nonnegative residual capacity.

**Proof.** It suffices to choose one blocker for each wedge, deleting extras. In a square, each of its four wedges assigns one blocker to a representative of a square edge. Assignments from the two ends of the same edge would form a triangle: the other two square vertices are adjacent, so their mates are joined by a forced free edge. Hence each of the four representatives receives exactly one assignment. The choices are the two coherent cyclic orientations, either of which uses one unit at each mate. They also block every square variant with a simple mate, because all four mates receive their respective blocker in the exchange.

Conversely, a triangle with two chosen blockers must involve a representative D_ab and two mates M_r,M_s. A blocker mate is adjacent in H to one of a,b. If both meet the same one, the forced edge rs would form a triangle in H. Otherwise an edge rs in H puts a,b,r,s in a square. The cyclic choice there rules out the triangle. No triangle can involve just one chosen blocker: D_ab has forced neighbors only a,b, and a chosen mate has a different parent. Triangles using no chosen blocker are absent by triangle-freeness of H. Thus bare wedge choices are unconstrained by triangle-freeness and each uses one unit of mate capacity at either endpoint of its edge in J.

Assign each edge of J to an endpoint under capacities B(v)−q(v). Necessity follows by counting the edges inside X. Sufficiency is Hall's theorem on the bipartite graph with an edge-token on the left and capacity slots at its endpoints on the right: a subset of edge-tokens has all endpoints in X and size at most |E(J[X])|. Add these bare-wedge blockers to either cyclic choice at each square.

A representative cap would also charge each bare-wedge choice to one of the adjacent support edges. The Hall proof does not impose those coupled capacities. A full host graph has further incidence constraints; this is not a counterexample construction for Erdős #151.
