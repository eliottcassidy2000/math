# Exact cycle-decomposition metric on tournament score fibers

Cycle 63/223. [Source 219](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000219-polyhedron-diameter-bound) motivates edge routes inside a fixed-degree polyhedral fiber. We derive a precise tournament-specific triangle-flip metric; no general polyhedron diameter improvement or historical priority is claimed.

## Theorem
For two labeled tournaments T,S with identical per-vertex outdegrees, let D be their disagreement edges oriented as in T. D is Eulerian (indegree equals outdegree at each vertex). Let m=|E(D)|, and c(D) be the largest number of simple directed cycles in an edge-disjoint decomposition of D. Then the shortest number of cyclic-triangle reversals from T to S is exactly

    dist_triangle(T,S)=m−2c(D).

For isomorphism classes with the same score multiset, quotient distance within the score-fiber triangle metagraph is the minimum of this expression over relabelings aligning endpoint scores: any quotient path lifts by aligning the labeled representative at each step, and any such labeled path projects.

If D has a directed triangle decomposition, the distance is m/3 and every shortest **labeled** path simply reverses the triangles of one such decomposition in any order. Thus the number of shortest labeled paths is exactly (m/3)! times the number of distinct triangle decompositions of D. This is an actual higher register than the scalar Hamming distance on tilings.

## Proof
Every directed k-cycle can be reversed by k−2 cyclic-triangle reversals, restoring all other arcs. For k=3 immediate. For k>3 use the chord v1,v3: one orientation makes triangle v1v2v3 cyclic, so reverse it first and then the shorter v1,v3,v4,... cycle; the other orientation makes the shorter cycle cyclic initially, so reverse it first and then the triangle. The chord is flipped twice. Applying this to an edge-disjoint decomposition maximizing c gives the upper bound m−2c.

For the lower bound, define potential F(D)=m−2c(D). Consider one triangle flip and let r be the number (0..3) of its arcs currently in disagreement. Thus m'−m=3−2r. Start with a maximum cycle decomposition of the old D.
- r=0: add the newly reversed triangle as a disjoint cycle, c'≥c+1.
- r=1: replace the removed arc in its cycle by the newly reversed two-edge path with same endpoints. The resulting closed walk decomposes into at least one directed simple cycle, so c'≥c.
- r=2: if the removed consecutive arcs belong to one simple cycle, replace that two-edge path by the new reverse of the third edge. If they belong to different cycles, the two remaining paths plus that new edge give a closed directed walk, yielding at least one cycle in their place. Thus c'≥c−1.
- r=3: remove the entire triangle. At most three old decomposition cycles touch it. If three distinct cycles were touched, their residual union is nonempty Eulerian and yields at least one cycle in their place. If fewer touched, at most two old cycles were lost. Hence c'≥c−2.
In each case F(D')−F(D)≤1. The inverse flip is also legal and the same argument applies, so absolute change ≤1. The target has potential zero. Every legal path must therefore have length at least the starting potential, proving equality.

If D decomposes into triangles, then c=m/3 because no cycle shorter than three exists, giving distance m/3. Each triangle flip can remove at most three disagreements, and a path of length m/3 must remove exactly three at each step, hence uses only original disagreement arcs, each once. Conversely every directed triangle decomposition can be flipped in any sequence because its arcs are disjoint. This proves the factorial count.

## Exact audit and scope
Independent BFS of all labeled tournaments through order five under cyclic triangle flips, and independent maximum decomposition DP on actual disagreement edges. Checked 10 ordered equal-score pairs at n3, 152 at n4, 7,736 at n5, total 7,898. All agree exactly. The formula refers to cyclic triangle flips within a score fiber, not single-arc flips changing the score vector or the diameter of arbitrary polyhedra. Maximizing the directed cycle decomposition may itself be hard; the equality is a structural metric, not an efficient computation guarantee.

## Three archive roots
- [June interval-reversal triangle theorem](https://github.com/eliottcassidy2000/math/commit/5cc72bfa85353413f59e3559dd87685c331100ac): keep the actual reversals and their chord repairs, rather than a raw distance guess.
- [March score-polytope spectrum fiber theorem](https://github.com/eliottcassidy2000/math/commit/47e1cb0488ae449899b31d6708298f7d82e0f01f): the score fiber is the right ambient space for this cyclic triangle metric.
- [March score fiber bundle and within-fiber flip statistics](https://github.com/eliottcassidy2000/math/commit/3bd03edf1cc17a4a6ab3464732c182d1de951e15): disconnectedness under a different move does not preclude connectedness under these exact cycle reversals.
Peer Hardy's theta-block hypersimplex metric prices named shortest paths in a restricted polyhedral orientation family. This tournament result retains the full disagreement-cycle decomposition, and in the triangle-tight family counts every shortest path exactly. It does not prove Chan–Pak or resolve the original A000568 recursion.
