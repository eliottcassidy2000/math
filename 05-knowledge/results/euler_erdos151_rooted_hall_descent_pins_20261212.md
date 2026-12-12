# A rooted Hall extension theorem for triangle edge palettes

Let T be any specified collection of triangles in a finite simple graph. Some graph edges F already have prescribed colors. Remove from T the triangles already containing both colors among their prescribed edges; call the remaining list R. Assume:

1. Each **unprescribed** edge belongs to at most three triangles of R.
2. Every subcollection Q of R contains, in its union, at least |Q| distinct **unprescribed** edges.

Then the entire partial coloring extends so every triangle of T has both colors. There is no incidence cap whatsoever on the prescribed edges. The criterion is sufficient, not necessary.

## Proof

By Hall match each remaining triangle to a different unprescribed edge of that triangle. Draw two arrows from the matched edge to the two other edges in its triangle. Prescribed edges are never matched, and have outdegree zero. Every matched edge has indegree at most two, by assumption 1 and its use as a matched currency in one of its occurrences. The underlying weak components are the components of the triangle incidence relation, with unused isolated edges allowed.

A weak component with an unmatched edge drains to its unmatched edges. Otherwise, the set of sites failing to reach any unmatched edge would be closed under both outgoing arrows. Each of its vertices contributes two arrows, and each can receive at most two. The set therefore has no incoming arrow either, contrary to weak connectivity. Put the prescribed colors on the prescribed roots and arbitrary colors on the other roots. For each matched site choose a successor that decreases distance to the root set and assign the opposite color to that successor's color. This alternates down a forest, and each triangle gets an opposite-colored pair on its matched site and chosen successor. With one spare variable in a component this proof is entirely elementary.

In a component with no unmatched site, every involved edge is unprescribed. The two-arrow digraph is 2-in/2-out, and its incidence graph is cubic on both sides. [Hadamard's physical near-Heawood exclusion](https://github.com/eliottcassidy2000/math/blob/923eb01b051a6207e4af8d2c780da8ad92a0be88/05-knowledge/results/hadamard_erdos151_book_four_nonexistence_heawood_descent_20261212.md), using [Funk–Jackson–Labbate–Sheehan](https://webspace.maths.qmul.ac.uk/b/jackson/detext.pdf), supplies even directed descent for precisely such a component. This step cannot conflict with prescribed data because the component has none.

## The palette of safe pins is a matroid

Fix T without discarding clauses, initially with every edge occurring at most three times. The ground set is graph edges; a set of edges is independent in the **transversal matroid** if it can be injected into T by incidence. The rank is |T| by Hall and the degree cap. Free edges permit a full matching exactly when they contain a base. Thus sets F of pins that satisfy the rooted Hall condition before seeing their actual colors are precisely the independent sets of the **dual** transversal matroid. Any such F is universally pinnable. In particular one can pick a maximum-weight certified pin set by ordinary matroid greedy, not by testing palettes; each oracle call is a bipartite matching. The characterization is of certified pin sets, not of all universally pinnable sets.

## More than one overcrowded edge per triangle

For a physical example, take K4 on A,B,C,D. Add arbitrarily many private pages on each of the adjacent edges AB and AC: each new vertex is adjacent only to the two endpoints of its chosen edge. Prescribe AB and AC **independently**. The core triangles ABC, ABD, ACD, BCD can be matched to BC, BD, AD, CD respectively, and every added page has a free edge appearing nowhere else. Thus both pins extend even if AB and AC both have arbitrarily many pages and share triangle ABC. Disjoint copies or clique-seam constructions can give arbitrarily many crowded edges.

Using T equal to all ambient triangles, any instance of the rooted Hall condition yields the independent-set certificate for Erdős #151: keep red plus ambient maximal two-vertex cliques. The red selector is triangle-free and hits all nontrivial maximal cliques. The result also applies on a chosen spanning subgraph carrying at least one triangle of each larger ambient maximal clique. None of these conditions is asserted for all graphs.
