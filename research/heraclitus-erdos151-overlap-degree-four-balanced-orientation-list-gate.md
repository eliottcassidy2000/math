# Erdős #151: balanced overlap orientation and a degree-four list gate

An all-order sufficient maximal-clique selector theorem; no restriction on ambient clique size and no general #151 proof. Extends the [degree-three one-share matching](https://github.com/eliottcassidy2000/math/commit/cc8fb069a9abef02ab33be48d280d761ff43a7f7).

Let Q be the graph of nontrivial maximal cliques of G, with C~D iff |C∩D|≥2. Suppose Δ(Q)≤4 and for every overlap pair C,D both |C\D| and |D\C| are ≥2. Then G has a triangle-free edge selector hitting every maximal clique, and thus β(G)≥H(n). In particular it allows four disjoint difference sets at a clique (the previous single-receiver construction could not deal with them).

## 1. Orient the receiver capacity

Every graph of maximum degree four has an orientation with indegree and outdegree at most two: add dummy edges pairing odd-degree vertices of each component, orient Euler circuits, delete dummy edges. Fix such an orientation of Q. For each clique C choose one literal pair p_C from the list L_C of pairs contained in C but in NONE of its incoming neighbors. Equivalently the pair hits each incoming difference C\D. Therefore the marked pair from C can only be retained in C itself and its outgoing neighbors. A receiving clique can see at most its own mark and two from incoming neighbors. This no longer guarantees triangle-freeness merely by counting marks.

For each clique with exactly two incoming neighbors D,E form one constraint on the three names C,D,E: forbid the three chosen pairs from forming the three edges of a triangle in C. If any chosen pair is not in C, or two coincide, the constraint automatically holds. Any triangle in F (the union of chosen pairs) would be inside an ambient maximal clique and would violate precisely such a constraint. Thus all these sparse constraints imply a selector.

## 2. Single forbidden completion, not a probabilistic bound

Given any two literal pairs in one of these 3-variable constraints, there is AT MOST ONE pair for the third name completing a triangle: if the first two are distinct and share one endpoint, join their two other endpoints; otherwise no completion. The constraint does not just forbid an abstract mask. Each clique-variable belongs to at most three such constraints (one at itself and at most two at its outgoing receivers). In an arbitrary order, as each variable is assigned, constraints for which the other two are already assigned forbid at most one list item each. Therefore whenever |L_C|≥4 for each nonisolated clique, direct greedy choice simultaneously satisfies every constraint. More precisely it suffices that |L_C| exceed its number of incident constraints. If the constraint hypergraph admits an elimination order in which each list size exceeds the remaining incident constraint count, color in reverse order. This is a deterministic list-core criterion even when some lists are small.

## 3. The physical list bound under symmetric difference ≥2

If C has any overlap neighbor then |C|≥4, due to at least two shared and two missing vertices. With no incoming neighbors every pair is allowed; with one incoming difference S of size≥2, all pairs touching S are allowed (≥2|C|−3≥5).

With two incoming differences S,T each size≥2:
* If disjoint, at least |S||T|≥4 pairs connect them.
* If |S∩T|≥2, every pair touching those two common vertices is allowed (≥5).
* If S∩T={x}, every pair incident to x is allowed (≥3), and a pair joining S\{x} to T\{x} gives one more, distinct.

Thus every nonisolated clique has ≥4 candidates. Isolated cliques have no constraints and choose any pair. The greedy lemma produces F, a spanning triangle-free subgraph of G meeting every nontrivial maximal clique (by its mark). Independent sets in F are safe; choose size H(n). No conclusion about a triangle-bichromatic coloring of all triangles; graphs with K6 are permitted.

**More general directed-list criterion.** A balanced orientation need not treat the two directions symmetrically. If incoming differences pass the actual list-count test above, the theorem applies even with singleton differences on outgoing arcs. To search an orientation where every incoming difference has size≥2, assign each undirected Q-edge to an allowed head (C allowed if |C\D|≥2) with indegree bounds max(0,deg(C)−2)≤indeg(C)≤2. This is an integral bipartite flow feasibility problem. The symmetric hypothesis is a simple sufficient instance. For a general orientation with indegree at most k, put a constraint on every triple of names among each receiver and its predecessors. A variable participates in at most (outdeg(C)+1)·binom(k,2) constraints. If its list of 2-element hitting sets for the incoming differences exceeds this count, the same greedy proof works; this wider criterion does not claim that such lists always exist.

## 4. Literal degree-four example

Let the central clique be disjoint 2-element blocks S_1,...,S_4 (size eight). For each i add two adjacent private vertices joined to every central vertex except S_i. No cross edges among exterior pairs. The resulting five maximal cliques each have eight vertices. Their overlap graph is K5 (degree four), all pairwise directed differences have size at least two (central/exterior difference two, distinct exterior difference four). The central four difference sets are disjoint, so no pair can avoid three neighbors: the earlier single-share scheme cannot mark a pair shared with at most one other clique. The new balanced-orientation/greedy-list construction produces a selector. Since G contains K8, no triangle-bichromatic palette exists, again showing the actual-maximal-clique progress is not a disguised palette claim.

## 5. Historical splice

- [THM-2270 simultaneous balanced cut and centered coefficient grid](https://github.com/eliottcassidy2000/math/commit/59b85d27153660d7a0873f7a2997ee79adf910d7): local cut receipts must be chosen jointly; in this setting, sparse incidence plus one forbidden completion ensures simultaneous avoidance without one huge global search.
- [Square-sum whole Latin blocks and prime clocks](https://github.com/eliottcassidy2000/math/commit/4adf3c8a15de2b68d13d2d5caf96c46df5396012): actual distinct edge coordinates are the lists; a forbidden completion is a unique missing square corner, not an abstract phase count. Physical overlap matters.
- [THM-4661 odd-degree field carrier list-critical exterior](https://github.com/eliottcassidy2000/math/commit/00116ae7807095930aa8d0dd69a30eb58875a3cb) removes easy list sites before a true obstruction. Here the analogous irreducible core must have list size no larger than its remaining triangle-completion constraint degree, and the 3-receiver bound is exact.

Peer bridge: [Shannon's ordered-link frustration forest](https://github.com/eliottcassidy2000/math/blob/8e98eb68385c5a1d363f5cfc7a27d78882bfc743/research/shannon-erdos151-ordered-link-frustration-forest-unbounded-pages.md) removes a binary constraint by ordering component ownership. The present lists have ≥4 choices, not just one phase bit; each physical triangle imposes a single forbidden completion. Cycles in the balanced overlap orientation therefore do not by themselves obstruct the greedy method. Both exploit sparse local constraints, but the present construction directly hits ambient maximal cliques instead of requiring every triangle to be bichromatic.

Open: arbitrary degree-four overlap with singleton differences and general graphs with much larger overlap.
