# Erdős #151: one marked edge per maximal clique, with overlap-degree three

A sufficient theorem on actual maximal cliques, not all triangles. This bypasses the stronger demand of a triangle-bichromatic edge coloring and covers examples containing K6 (where that demand is impossible). The original problem is [EGT #151](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/151.lean).

Let Q be the graph on G's inclusion-maximal cliques of size ≥2, with an edge C−D exactly when |C∩D|≥2. Then:

**Theorem.** If Q has maximum degree at most three, G has a spanning triangle-free subgraph F hitting every nontrivial maximal clique in an edge. Consequently β(G)≥H(n), as an independent set in F cannot contain such a clique in full. No restriction on sizes of the cliques or vertex degrees of G. More generally the following exact matching criterion suffices even at high overlap degree.

## 1. Literal private and single-share pairs

For each maximal clique C let a pair p⊂C be private when it is contained in no other maximal clique. If C has such a pair, mark one. Let U be the remaining cliques, all of whose pairs are shared. For C∈U, make a bipartite assignment edge C→D, D∈V(Q), if some pair in C is contained in exactly C and D (no other maximal clique). Store an actual witnessing pair on that assignment edge.

If this bipartite assignment graph has a matching covering U, mark the corresponding witnessing pair per C∈U. The union of all marked pairs is a subgraph F of G. Every maximal clique C contains its own marked pair and possibly ONE marked pair from another clique, because all cross-retention is through the matching. Some of those marks may coincide, which only helps. Thus F has at most two edges inside each maximal clique. Any triangle of F would be contained in a maximal clique of G, forcing three distinct marked edges there. Impossible. This proof uses only actual maximal cliques, not a 2-coloring of every triangle.

## 2. Why degree three gives the matching automatically

For fixed clique C with neighbors D_i in Q, let S_i=C\D_i. Each S_i is nonempty because distinct maximal cliques cannot contain one another. A pair inside C is private iff it hits all S_i. In particular:
- 0,1,2 neighbors: choose one vertex in each nonempty difference set, filling out to a pair when one vertex suffices. Every such C has a private pair.
- 3 neighbors: if two difference sets meet, choose a point of their intersection and a point in the third (fill to a pair if equal). Again private.
- Thus a C∈U at degree three has three pairwise disjoint nonempty difference sets. For any desired target D_i, choose the two endpoints from the OTHER two difference sets. They avoid D_j,D_k (one endpoint outside each) and are both contained in D_i. The pair is in exactly C,D_i. Therefore all three neighbors are allowed targets.

When Δ(Q)≤3, every C∈U has three allowable targets and each receiving clique has at most three incoming assignment edges (all correspond to actual overlap adjacencies). For any subset A⊂U, counting the 3|A| assignment incidences gives 3|A|≤3|N(A)|, i.e. Hall. This proves the marked selector constructively. The matching criterion also applies to triangle-free Q of arbitrary degree: every pair is contained in at most two maximal cliques (otherwise three of Q's cliques form a triangle), so every neighbor of a nonprivate clique is an allowable target. It then suffices to check Hall between nonprivate cliques and all cliques, without the degree cap.

If G is given by its maximal clique list, the pair availability and matching are finite explicit operations. We do not claim maximal clique enumeration is polynomial in arbitrary graph size.

## 3. Stronger than legal palettes: explicit K6 overlap

Take central C={0,1,2,3,4,5}, a complete graph. For i=0,1,2 add x_i joined to precisely C without i; no edges between x_i. Every maximal clique is size6: C and C_i=(C without i)∪{x_i}. Their overlap graph is K4 (degree 3). C has no private edge because every pair lies in at least one of C_0,C_1,C_2. The three exterior cliques have private edges involving x_i. Choose central pair {0,1} retained only in C,C_2; mark each exterior clique using a private edge. Four marked edges suffice, with at most two per maximal clique. G contains K6, so no red/blue triangle-bichromatic edge palette exists (R(3,3)=6), yet the actual maximal-clique selector exists. This distinction is essential: the nontrivial max-clique constraints are weaker than hitting every subtriangle.

A scale family can replace central size6 by any size ≥6 with the same construction; more broadly arbitrary graphs satisfying the overlap cap admit the theorem, regardless of number of cliques.

## 4. Exact finite control

Enumerated all 33,866 labeled graphs of orders 2..6. Enumerate maximal nontrivial cliques, build Q, compute pair ownership, augment matching using the stored targets, and verify selected subgraph triangle-free. In this census all pass the maximum-degree-three hypothesis, 675 have at least one nonprivate clique (maximum 8 nonprivate cliques in a tested graph). Explicit 9-vertex K6-overlap control: four cliques, one nonprivate, four selected pairs. {"stats":{"total":33866,"covered":33866,"bad":675,"maxBad":8},"k6example":{"C":4,"bad":1,"edges":4}}. Enumeration not used as proof for arbitrary sizes.

## 5. Three niche historical bridges

- [March fixed-Hamiltonian-frame tilings-to-graphs](https://github.com/eliottcassidy2000/math/commit/ed309d28561b839891f5e07885c30975f9a96bba): mandatory marked physical edges and free edges should be represented by a literal carrier, not identified by isomorphism. Here each clique gets an actual pair, and possible receiver multiplicity is computed on that pair.
- [Exact equal-height alternative representatives within one Hamilton frame](https://github.com/eliottcassidy2000/math/commit/577a5b02698c6ae07c72f29c7e3da5f9dc4e6ce9): the different marks need distinct addresses even at equal aggregate count. Here Hall matches clique labels to separate receiving cliques, not just an edge-count budget. 
- [Three-face availability Helly defect THM-3286](https://github.com/eliottcassidy2000/math/commit/0133a42b277dec723e4813b1b22b648aacb00050): pairwise face availability is insufficient for a common origin. The exact three-difference-set transversal decides when an original clique can choose a private pair, and the failure creates three explicit single-share choices rather than an unspecified conflict.

Peer bridge: [Neményi's Hall directed-circuit compiler](https://github.com/eliottcassidy2000/math/commit/28a5259e0f50087cf1ed80cd0dadd8914ae289cf) matches triangle clauses to representative variables. This instead matches maximal cliques to allowed **receivers of pair overlap**, and the degree-three balance forces no clique to receive three marked edges. Therefore it works on K6-containing graphs and does not require triangle-bichromaticity. This is an exact new sufficient route, not #151 in general.

Next target: maximum overlap degree four, where a clique may have four pairwise disjoint difference sets, making it impossible to guarantee single-share pairs. Need a controlled two-receiver arrangement avoiding a triangle rather than just an aggregate degree budget.
