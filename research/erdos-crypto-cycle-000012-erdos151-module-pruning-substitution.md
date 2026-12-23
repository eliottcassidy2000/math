# Cycle 79/223 — module pruning and exact substitution law for Erdős #151

[Note 000012](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000012-pq-zcash/README.md) motivates the separate mathematical theme of forgetting internal state while preserving the interface. Apply it to the [actual Erdős #151 conjecture](https://conjectures.io/problems/erdos151-erdos-151): beta(G)=n−tau(G) is the largest vertex subset containing no maximal clique of G of size at least 2; conjecture beta(G)>=H(n), minimum independence number over n-vertex triangle-free graphs. A triangle-free spanning subgraph meeting each nontrivial maximal clique in an edge (a selector) suffices but is not equivalent to the conjecture.

## Module pruning theorem: actual conjecture, not just the selector reduction

In any graph G let M be a module (every external vertex is adjacent either to all or none of M). Let C be the set of vertices in G[M] that are nonisolated IN M. Then
[
\beta(G) \ge \beta(G-C)+\beta(G[C]).
]
Proof: take optimal safe sets in G-C and G[C], and unite them. Any nontrivial maximal clique Q of G disjoint from C is still maximal in G-C, so is not contained in the union. If Q meets C, its intersection with M must be maximal in G[M]: any extension in M is adjacent to all Q outside M by modularity. Since an isolated vertex in M cannot share a clique with C, this intersection lies in C, and as C has no isolated vertices it is a nontrivial maximal clique of G[C]. The second safe set misses it. This proves the inequality without requiring a selector or that G[M] be connected.

H is subadditive, by disjoint union of triangle-free witnesses attaining the minima H(n1) and H(n2). Thus if C is nonempty and proper and both smaller induced graphs satisfy #151, then so does G. **Every inclusion-minimum counterexample to #151 has no proper module containing an edge** (in particular no true twins and no nontrivial complete or internally connected modules). It is connected, since beta and n add over components. Only independent nontrivial modules can survive, so all nontrivial children of the maximal modular decomposition are independent twins; The quotient is necessarily prime: a complete quotient would make G complete multipartite, whose beta is n minus its smallest part and hence >=ceil(n/2)>=H(n) (use a matching as triangle-free witness), while an edgeless quotient contradicts connectedness. Thus the prime quotient may be studied with independent blow-up weights. This is an unconditional structural reduction of a hypothetical minimum counterexample, not a proof of its nonexistence.

## Exact weighted substitution law

Let G be a base graph with no isolates, and replace each vertex v by a nonempty graph F_v, complete cross joins for edges of G. Let beta*(F) be largest set containing no maximal clique of ANY size (including singleton). It equals beta(F) minus number of isolated vertices of F. Put b_v=beta*(F_v), w_v=|F_v|-b_v. Then the product P has
[
\beta(P)=\sum_v b_v+\max_{S\subseteq V(G):\text{ no maximal clique of G contained in S}}\sum_{v\in S}w_v.
]
Proof: declare a fiber active iff its selected vertices contain a maximal clique of that fiber. Every maximal clique of P is exactly the union of maximal cliques in the fibers supporting a maximal clique of G; it has size at least two since G has no isolates. Therefore the active support must omit at least one vertex in each maximal base clique, and this is sufficient. An active fiber can be filled completely and an inactive fiber contributes exactly b_v. This gives the formula and a constructive optimizer. Isolated base vertices contributed separate components beta(F_v), so remove them first if needed.

In particular if all fibers have no isolates and individually satisfy #151, the product satisfies #151 for an ARBITRARY base: beta(P)>=sum beta(F_v)>=sum H(|F_v|)>=H(|P|). Exact proof requires no triangle-free selector of the base.

## Sharp selector interface (separate statement)

Let B consist of base vertices whose fibers have an isolated vertex, and suppose each fiber outside B admits a triangle-free selector (and by construction has no isolates). Then P has a selector iff there exists a triangle-free subgraph of G[B] containing an edge of each maximal clique of G lying entirely in B. Necessity: retain one isolated representative from each B fiber. For any such maximal base clique, these representatives form a maximal clique of P, so the selector restricted to them hits it. Sufficiency: blow up that B-subgraph along all B fibers by complete cross bipartite edges; on each non-B fiber keep its internal selector. Keep no other edges. This is triangle-free, as there are no links between these pieces, and every maximal clique of P is hit either in a non-B fiber or by the blown-up B-selector. No assumption on internal selectors of B fibers.

## Finite replay and historical bridges
382 random nonisolated base graphs on 2–4 sites, fibers of sizes 1–3, exact maximal clique and vertex-subset enumeration matched the weighted formula. In 277 of these products with <=15 edges, exhaustive triangle-free selector enumeration matched the interface equivalence. Every small non-B fiber has a selector, as required.

- [July THM-1960 regular seed/tournament spectral substitution](https://github.com/eliottcassidy2000/math/commit/49a4422fc7df0513f7ab8677f5dee935dcd977d0): exact factor interface changes from spectral eigenspaces to active maximal-clique fibers.
- [October Sierpinski lexicographic blowup gains / Collatz midpoint](https://github.com/eliottcassidy2000/math/commit/26967fe4cb106d34c489cc5279c11103d1080739): deleting a whole interior may be safe precisely with a marked interface, here only the isolated vertices of a module need remain.
- [October circulant two-base-point lexicographic locking](https://github.com/eliottcassidy2000/math/commit/a551aed5d01e24087c2ece50e9e3680a07aa5fd7): independent child modules replace the old homogeneous rotational child type in the hypothetical counterexample.
- [Peer exact odd-carousel arbitrary inflation topology](https://github.com/eliottcassidy2000/math/commit/9594c2d3a9d041771471ce6100196787567cc366) and [peer full H1 classification](https://github.com/eliottcassidy2000/math/commit/e09f9dd11331ea6d38cb4854b23436d47c8f5657): both remove internal state via modular decomposition. Here the non-independent modules are provably absent from any minimal counterexample to a specific open Erdős problem.

#151 still open; the remaining difficulty includes independent blow-ups of prime graphs and prime graphs with no nontrivial module.
