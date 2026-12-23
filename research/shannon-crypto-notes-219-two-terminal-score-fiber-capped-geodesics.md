# Exact capped cycle-reversal geodesics in two-terminal score fibers

## Dedicated 000219 reading

[000219 polyhedron diameter](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000219-polyhedron-diameter-bound) studies convex layer systems and links, uses a hard-core partition potential and Harris–Kleitman intersection inequality, then a container dichotomy for shared faces or two low-count shores. Many small quota reductions let one halve support r times at cost 2^{O(r²)}d^5, giving an n^{O(sqrt(log d))} bound. Its normal-complex transfer needs connectivity while PRESERVING every common marked element. Read intro, layers, colors, counting, limits, partition, dichotomy, rounds and diameter mathematical TeX; no independent Lean run. Here is an exact score-fiber analogue where this preservation property can fail under bounded move arity, and the defect can be read without enumerating orientations.

## Two-terminal model

Let H be the free-edge graph formed by k internally vertex-disjoint paths from u to v, of positive integral physical lengths ell_i. There may also be frozen arcs (e.g. in a complete tournament); subtract their contributions from the desired labelled scores, so all subsequent degrees are those of the free graph. A free internal vertex has degree two. If its required outdegree is 1, the orientations along that path must continue across it. If it is 0 or 2, the incident free edges are uniquely fixed at that vertex, and propagating along the path fixes all of its arcs; inconsistent requirements give an empty fiber. Thus each path is either uniquely fixed, or all its internal vertices have score 1 and it is active, with exactly two possible orientations, u→v or v→u. This includes length-one paths with no internal vertices. The endpoint scores fix the number r of active paths pointing u→v. Every r-subset of the active labels is a physical orientation with the required scores, and no other choice is possible (assuming endpoint score compatibility).

A directed cycle in this graph consists of two oppositely oriented active paths. Reversing it exchanges their membership in the r-subset. Now allow only cycles of total length at most L. Define a named threshold graph Q on the active path labels by

    i~j iff i!=j and ell_i+ell_j<=L.

The capped cycle-reversal graph is exactly the r-token graph of Q. This is a metric isomorphism at the level of actual named orientation states, not a quotient approximation. For L sufficiently large to include every pair it is the Johnson graph.

## Exact distance, general token graph principle

In any finite connected graph Q, the distance between two equally sized token subsets A,B (one move slides an occupied site to an unoccupied neighbor) is minimum earthmover cost: match A\B to B\A minimizing the sum of graph distances. More generally it is infinite iff some connected component has unequal token counts, and otherwise the costs sum over components.

Proof: each move transports one token along one edge, furnishing a feasible integral edge flow from A\B to B\A, so its length is no less than the minimum cost. Conversely take a minimum integral nonnegative directed edge flow with divergence 1_A−1_B, obtained by choosing shortest paths of a minimum matching. At any intermediate configuration C reached by using some of its edges, the remaining flow has divergence 1_C−1_B. If C!=B, summing divergence on C gives |C\B|>0, so there is a remaining directed edge from an occupied to an unoccupied site. Execute it and decrement its remaining multiplicity. When C=B the process may stop; no more than the original flow cost moves were needed. This proves equality and is constructive. The same argument works per component.

## A single matching deficiency reads every distance

A threshold graph Q from the path lengths has one nonisolated component at most: every nonisolated vertex other than a shortest label is adjacent to a shortest label. This component has diameter <=2. All other vertices are isolated. Let two states A,B agree on every isolated label; otherwise they cannot be connected. Set D_minus=A\B, D_plus=B\A, Q0=|D_minus|=|D_plus|. Let nu be the maximum bipartite matching size on the allowed edges of Q between the two named shores D_minus and D_plus. Then

    dist_L(A,B)=2 Q0−nu.

Indeed each direct pair costs 1, each nondirect pair costs 2. A maximum direct matching can be completed to an arbitrary bijection at cost 2 for every unmatched pair. The bipartite criterion ell_i+ell_j<=L is nested by length order, so an ordinary greedy threshold matching suffices (match a longest available left label to a shortest compatible right label; if none exists discard that left label; swapping in such a pair preserves optimality). This evaluates the geodesic without BFS over orientation boards.

The unrestricted cycle distance is Q0. The physical arc Hamming distance between the endpoints is sum_{i in D_minus union D_plus}ell_i, not their move distance. If the total weight of a move is its physical number of reversed arcs, any sequence costs at least this Hamming distance. Under unrestricted cap direct pairings achieve this lower bound, preserving every arc common to A and B.

## Exact normality / common-facet test

Let D=D_minus union D_plus. We insist that every common physical arc keeps its endpoint orientation throughout the path. In two-terminal model this means never moving any token outside D. Thus the relevant graph is the q-token graph of Q[D], with q=|D_minus|. A nontrivial pair A!=B has a common-arc-preserving path iff Q[D] has no isolated vertex. Proof: every site of D has different occupancy at the endpoints, so any isolated site obstructs movement. If there are none, Q[D] is connected because it too is a threshold graph. All remaining differences can be balanced by token transport. Moreover a shortest path can then preserve every common arc, since Q[D] still has diameter <=2 and its direct bipartite matching between the two shores is unchanged. Conversely if Q[D] has an isolated label, every possible uncapped-in-state but capped-in-move path must modify some common path at an intermediate time or be impossible altogether.

Example: active path lengths (1,3,3), cap L=4. Q is a star. Take r=1 and states occupying the two different leaves. Ordinary distance is 2 via the short path, direct distance would be 1 without the cap. Both common endpoint states have the short path unoccupied. Every possible geodesic temporarily occupies it. This is a literal failure of common-facet-preserving connectivity in a score fiber, exactly the hypothesis one cannot silently assume when transferring 219's layer-system bound. Without a cap, every pair has a common-arc-preserving geodesic via a direct pairing.

Independent finite replay used 350 deterministic pseudo-random combinations of k=3..7, path lengths 1..6, caps 2..12 and nontrivial r; built actual token states and BFS, compared every connected pair's distance and common-coordinate-constrained BFS with the two formulas. All 28,939 distance and 28,939 facet comparisons agreed. No claim of general score-fiber shortest cycle distance beyond the two-terminal model.

## Three archival connections

- [Antipodal CRT support packing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-digit-cubes-crt-support-packing.md): a compatible direct repair requires disjoint named supports. Here direct maximum matching is the exact price of retaining physical lengths; missing direct pairings require a relay rather than removing the underlying labels.
- [Persistent quota ties](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/analytic-quota-ties-finite-intersection-jet.md): a coarse equal cost is not enough for common-facet identity. The min-route law and facet test are separate and both exact, including when many direct matchings tie.
- [Cactus cyclic bond units](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cactus-cycle-bond-units-exact-field-degrees.md): isolated cyclic blocks support independent repairs; here cycles share two actual endpoints and cannot be handled as independent cactus clocks. Q captures the joint path lengths.

Connects peer's sharp pinned-arc arity theorem (worst-case number of arcs per move across all fibers) to exact distance under an arity cap in a fixed multi-path fiber. The earlier signed two-terminal coupling theorem keeps a common endpoint law; this keeps the actual path occupancy tuple. Different cost functions, same named seam. 
