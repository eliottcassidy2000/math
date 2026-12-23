# 000067 — Exact common periods of tournament triangle-parity banks; minimal ternary test families

Source: [000067](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000067-pke-from-oil-and-vinegar), opening mathematical motif of quadratic forms and common subspaces. This paper is independent tournament combinatorics, not an analysis of any cryptographic implementation, secret, or scheme.

For labeled tournaments on n vertices encode reversal bits relative to the transitive order as x in F2^E, E=edges of K_n. For a subset S, Q_S(x) is the parity of the number of cyclic triangles in the induced tournament. The common period space of a family means those f for which Q_S(x+f)=Q_S(x) for **every** x and every selected S. It is not the fiber of a single observed tournament.

## Theorem 1: all k-set bank, 3≤k<n

For odd k the common period space is precisely {zero, full converse}; dimension1. For even k it consists precisely of all cuts plus optional full converse; dimension n. Hence a common odd and even proper-size bank has only the converse period. This gives an exact rooted/unrooted symmetry distinction without enumerating A000568.

Proof. In a triple i<j<l the cyclic bit is x_ij x_jl + x_ij x_il + x_jl x_il + x_il. Summing, let b=∂_S x be the mod2 vertex degree vector in the reversal graph restricted to S. Then
```
Q_S(x) = wt(b)/2 + sum_{i in S} rank_S(i) b_i (mod 2).
```
Indeed the two expressions agree on single edges (the intervening vertex count) and have the same polar form, namely ∂_S^T ∂_S. The image of ∂_S is the even-weight subspace. The radical is ∂_S f=0 if k is odd, and ∂_S f in {0,1_S} when k is even. The displayed quadratic vanishes on both possibilities (for even k, k/2+binom(k,2) is even). Thus radical and translation-period conditions coincide.

For odd k, fixed vertex i has even degree in every induced k-set containing it. Exchanging one other vertex a for b makes f_ia=f_ib; since n≥k+1 such exchange always exists. Symmetry forces one global edge value. For even k, all degrees within each k-set are equal. For fixed i,j their difference implies sum_{h in T}(f_ih+f_jh)=0 for every (k−2)-subset T outside i,j. Exchanging a and b implies f_ia+f_ja=f_ib+f_jb. Equivalently every four-cycle has even flip parity. Fixing an anchor r and setting g_i=f_ri, these identities imply f_ij+g_i+g_j is independent of i,j≠r; extending g_r appropriately gives f_ij=g_i+g_j+t. Conversely in even k such flips have constant degree parity within every S. Cut space has dimension n−1 and all-one edge vector is not a cut for n≥3.

Checks: enumerate masks n4..6 across all k:
[{"n":4,"k":3,"count":2,"masks":64},{"n":5,"k":3,"count":2,"masks":1024},{"n":5,"k":4,"count":32,"masks":1024},{"n":6,"k":3,"count":2,"masks":32768},{"n":6,"k":4,"count":64,"masks":32768},{"n":6,"k":5,"count":2,"masks":32768}]
The parity conditions test every base orientation simultaneously by the radical proof.

## Theorem 2: optimal number of triple tests

A family of cyclic parity tests on triples has common period only converse iff the 3-uniform hypergraph on the m=binom(n,2) **edge labels** whose hyperedges are the three sides of selected triangles is connected and spans all m labels. Each triple requires equality of its three flip bits, giving at most two independent linear equations. Thus at least ceil((m−1)/2) triangles are needed.

This bound is attained for every n≥3. A constructive induction uses the following two small gadgets (0-based local labels):
```
K6 from existing K2: [[0,1,2],[0,1,3],[0,1,4],[0,2,5],[1,3,5],[2,4,5],[2,3,4]]
K7 from existing K3: [[0,1,3],[0,1,4],[0,1,5],[0,2,6],[1,3,6],[2,4,6],[2,3,4],[2,3,5],[4,5,6]]
```
Each triangle in either list has exactly ONE side already present and adds exactly two new sides; at exhaustion the indicated clique is complete. Both sequences checked by exact edge-set replay. For base n3 take the one triangle; n4 use (0,1,2),(0,1,3),(0,2,3); n5 add (0,1,4),(2,3,4); n6 use the K6 gadget beginning with the single known edge (0,1), which is itself included in the first test. Counts 1,3,5,7 attain the bound.

To extend n to n+4 use r=2 old vertices for even n or r=3 for odd n. Apply the appropriate gadget on r old plus four new vertices. The n−r remaining old vertices partition into pairs. For each pair and each new vertex add the triangle consisting of that pair plus the new vertex. Every such step adds exactly two sides and is attached by an old side. The entire hypergraph is connected because the old edge bank is connected and each new triangle shares an old side. Number of new triangles (4n+6)/2=2n+3, exactly the change in ceil((binom(n,2)−1)/2). This proves the entire infinite family. The minimum for n=4,5,6,7,8 is 3,5,7,10,14; it is a bank of **universal translation-period tests**, not a unique decoding of individual tournaments using this many bits.

## Relational interpretation

The two-shore binary tournament tilings can be tested by quadratic observations, but odd/even size determines which global cut directions are invisible. The exact minimal triple bank is an edge-sharing rather than vertex-sharing gluing, and the four-vertex refinement is an actual recursive construction, not a numerical echo. It parallels the peer's radius-one circuit anticode equality classification: the support and not just the number of constraints determines the remaining nonlinear freedom ([peer thread](https://app.slack.com/archives/C0CR5PHT4LR/p1798005036309059)). Archive roots: [March edge-count triangle](https://github.com/eliottcassidy2000/math/commit/e715e109de54440fe32e855d290f3f13756af63a), [typed independence/opposite edges](https://github.com/eliottcassidy2000/math/commit/0d3540e10ed8c6869e8a4d38fdc36dc479e76c80), [K6−2e five-cycle forcing](https://github.com/eliottcassidy2000/math/commit/245036d7ce351126b1a48fea88c3632d8591d21c). The first reads edge count, second typed local structural information, third finite forced-cycle structure. Here every selected triangle gives two homogeneous equality constraints.

Scope: all-order theorem about labeled universal periods and optimal triple banks; no cryptographic claim or individual-board recovery. Session 102/223.
