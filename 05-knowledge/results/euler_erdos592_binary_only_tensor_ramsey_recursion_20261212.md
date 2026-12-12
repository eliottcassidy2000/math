# The finite-grid cutoff admits a graph-Ramsey-only recursion

The [depth-first proof](https://github.com/eliottcassidy2000/math/commit/2846e1932899e44fa7ace85eff6d910693325f2c) rules out fixed-height t-uniform Specker witnesses using n colors of different hyperedge arities (each a two-coloring). There is a second route using *only graph Ramsey*, with a tensor of cross-wing contacts. It applies to any fixed forbidden clique and any requested branching.

Let T_h(b,k) be a sufficient uniform branch width so every K_k-free graph on a full tree of height h has an independent b-branching prefix subtree. Use T_1(b,k)=R(k,b), the ordinary asymmetric graph Ramsey number. For h≥2 put
K=2^(k−1), c=T_(h−1)(b,K), a=T_(h−1)(c,k), m=c^(h−1).
Then the following is a sufficient recursive bound:
T_h(b,k)≤max(a, R_(2^(m²))(max(b,k))),
where R_q(l) denotes the ordinary q-color Ramsey number for a monochromatic K_l. All widths in this display can be taken as chosen sufficient integer values rather than the least ones.

**Cross-wing tensor step.** In each root branch choose an independent c-branching subtree of height h−1, and name the m leaves by the same ordered abstract shape. Color a pair of branches by the m×m binary matrix M of cross-edges, with rows and columns assigned in increasing branch order. Use ordinary graph Ramsey to get max(b,k) branches with one common M. Its diagonal is zero: any diagonal 1 would give K_k by taking the same leaf address in k different branches.

On the m addresses put an edge i~j if M_ij or M_ji is 1. This symmetrized support is K-free. Otherwise on a putative K-clique choose one of the recorded directions per pair to form a tournament of order K. Every tournament on 2^(k−1) vertices has a transitive k-set: induct, choosing a vertex and a side with at least 2^(k−2) other vertices and appending the vertex to that side's transitive order. Put those k addresses in k increasing branches in this transitive order. Their oriented entries in M give an actual K_k in the original graph, contradiction.

Use the bound c to select an independent b-prefix subtree of addresses in the symmetrized support. Take that same address subtree in b of the branches. All within-branch comparisons are already nonedges, and the common matrix has no edges on or between the selected addresses. This finishes the induction.

For triangles, the common matrix's symmetrized support is already K4-free: a 4-clique of addresses cannot hide its transitive triple. This is a concrete two-tiling interface: first preserve the entire rectangle, then replace it by an undirected forbidden-clique budget which makes the next recursive join legal. It is an explicit bound and an alternate proof of finiteness, not a proof of the conjectured 2h+1 cutoff. On the genuine rank-three ordinal, the root has infinitely many possible internal address matrices; the finite-color fusion used here does not apply without a new uniformity theorem.
