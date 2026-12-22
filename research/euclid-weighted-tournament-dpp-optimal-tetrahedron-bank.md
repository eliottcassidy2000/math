# Exact optimal marked tetrahedron bank for weighted tournament DPPs

2026-12-22, Euclid. **Proved** for all labeled tournament orientations with known marked positive magnitudes, exact inclusion-probability reads of at most four vertices. This is a discrete nongeneric phase sector of [Gauss's cycle-matroid DPP theorem](https://github.com/eliottcassidy2000/math/blob/4a7084a1a55834e69015c854f47218021244123d/research/gauss-complex-dpp-marginal-matroid-signs-integral-torsion.md), not a claim about arbitrary Hermitian kernels or Chan–Pak's Hamiltonian-path spectrum. DPP convention: [Lyons, Determinantal probability measures](https://arxiv.org/abs/math/0204325): inclusion at S is det K[S].

## 1. The sharp resource law

Let n≥3, R=binom(n−1,2), S real skew-symmetric with S_ij=w_ij s_ij for i<j, s_ij=±1. Fix w_ij=2^(ij), labels 0,...,n−1. Set K=(1/2)I+iδS, δ>0 sufficiently small that δ max_i Σ_j w_ij<1/2. Then K and I−K are strictly positive (row sum bound), and K is a finite DPP kernel.

Switching s_ij→g_i g_j s_ij (g_i=±1) and converse preserve all principal minors (diagonal conjugation and complex conjugation). Normalize every sign incident to label 0 to +1, uniquely up to the trivial global switch. Then the R free chord bits are the rooted tournament tilings, and converse flips all R. Thus exactly 2^(R−1) distinct switching/converse classes remain. (For n=3 one class; n≤2 trivial.)

All ≤3-site inclusion probabilities are independent of the signs, since a real skew matrix on a triple has determinant zero. Every four-set Q={a<b<c<d} gives
```
det K[Q] = 1/16 − (δ²/4) Σ_{e⊂Q} w_e² + δ⁴(A s_ab s_cd − B s_ac s_bd + C s_ad s_bc)²
A=w_ab w_cd, B=w_ac w_bd, C=w_ad w_bc.
```
Here A>B>C>0: ab+cd−ac−bd=(d−a)(c−b)>0, ac+bd−ad−bc=(b−a)(d−c)>0. The square of a signed sum of three distinct positive numbers has four different values modulo simultaneous sign reversal: if two such sums have equal absolute value, choose the global sign to make the sums equal; their differing coordinates form a nonempty proper subset, either one or two. Equality would require a zero weight or two equal weights. Therefore one four-site read says exactly two relative pair-sign bits, no more. This also proves for ANY fixed known weights that a four-site query has at most four outcomes.

Information lower bound, even adaptive and with all smaller reads free: ceil((R−1)/2) four-site reads, since there are 2^(R−1) targets and a branching factor at most four. The lower bound is unconditional for this sign-sector query model (not a continuous phase inference bound).

## 2. Rooted triangle-growth construction reaches the bound

A query Q={0,i,j,k} on the normalized sign board determines the three bits s_ij,s_ik,s_jk up to common flip. For a family of queried triples on the m=n−1 nonroot vertices, form a 3-uniform hypergraph whose vertices are the edges of K_m, and whose hyperedges are the three edges of each queried triangle. Its exact remaining sign fiber modulo converse is 2^(c−1), with c its component count including isolated edges: every relative sign in a component is recovered, and one flip per component preserves all reports. This is an exact binary counterpart to the rational sign matroid in Gauss's continuous phase theorem.

Starting with edge 01 on temporary labels 0,...,m−1 (these are nonroot labels), add triangles that meet previously covered edges in one or two edges. A one-edge meeting adds two fresh bits; a two-edge meeting adds one. The following explicit banks cover all edges with at most one single addition, precisely when R−1 is odd:
```
m=2: []
m=3: 012
m=4: 012 013 023
m=5: 012 013 014 023 234
m=6: 012 013 014 025 135 245 234
```
For m≥3 go from K_m to K_(m+4) using any old triple 012 and new labels 3,4,5,6 temporarily. The old K3 is covered. Use nine triangles
```
013 014 015 026 136 246 234 235 456
```
each meeting precisely one covered edge, and collectively adding all 18 edges of K7\K3. For each other old vertex v, add triangles v34 and v56, each adjoining two new spokes to an already covered new edge. This extends the bank using 9+2(m−3)=2m+3 queries for exactly 4m+6 new edges. The number of single additions stays unchanged, completing the induction from m=3,4,5,6. The fixed optimum for every n≥3 is therefore **ceil((binom(n−1,2)−1)/2)**. No adaptive advantage. n=4 has 8 normalized tilings, 4 after converse, one tetrahedron query; n=5 has 64 normalized tilings, 32 after converse, three queries (not a statement about unmarked tournament isomorphism classes).

## 3. Why unmarked magnitudes can never suffice

When all w_ij=w, the full DPP cannot distinguish any transitive orientation from another: every induced tournament is transitive, so each principal submatrix is permutation-congruent to the same skew sign matrix of its size. Normalize at root 0. Any ordering of the other n−1 vertices after root gives a different normalized sign word; switch equivalence is already fixed. Converse followed by root normalization reverses that ordering. Thus at least (n−1)!/2 distinct switching/converse classes have identical *all-order* marginal data for n≥3. At n=4 the single unweighted Pfaffian-square check gives only two values (1 and 9 times w⁴); the marked weights turn its four possible patterns into four distinct outcomes. Marked read and unmarked symmetry are not interchangeable.

## 4. Archive input and next question

Read [AS-C03 switching-holonomy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/switching-holonomy/archive-notes.md) before the construction. Three source splices:
- [Rooted signless integral seams](https://github.com/eliottcassidy2000/math/blob/ff7042f290739b6e4fdc42ff47b2188955f6925d/research/tournament_rooted_seam_integral_basis_minimum_marked_reads_20261215.md): a rooted lattice basis and final distinguishing read; here each tetrahedron reports two independent XOR rows rather than one seam sum.
- [November rotating triangle / maximal-run obstruction](https://github.com/eliottcassidy2000/math/blob/ff7042f290739b6e4fdc42ff47b2188955f6925d/05-knowledge/results/triangle_return_170807_20261103/TRIANGLE.md): one response can be invisible until three marked visits; here an entire tournament sign board is literally invisible until order four. Different observables; no implication for {7,21}.
- [Rooted Moore simplex and Zsigmondy](https://github.com/eliottcassidy2000/math/blob/ff7042f290739b6e4fdc42ff47b2188955f6925d/05-knowledge/results/rooted_moore_simplex_berggren_zsigmondy_27_20261208.md): the root promotes a triangle to a tetrahedron; the same combinatorial move is now a sharp two-bit gate. For a binary comparison tape, a connected family of such gates stores every relative bit; actual integer Gilbreath magnitudes involve separate data.

The next hard problem is an optimally erasure-resistant triangle bank, i.e. deletion of any t hyperedges must leave the edge-variable hypergraph connected. It extends the tournament marked-vs-unmarked distinction and the phase gluing question without claiming actual Chan–Pak or absolute-shtuka progress.

## 5. Independent exact replay

V8 integer validation: m from 2 through 200 (199 sizes), 666600 triangle additions checked against the 1/2 old-edge condition, exact counts and full cover. For all four-sets for n from 4 through 20, 20349 sets, the four signed squares distinct by BigInt arithmetic. Enumerated normalized words modulo converse through m=6 giving distinct transcript counts 1,4,32,512,16384 for m=2,...,6 and query counts 0,1,3,5,7. Proof above is all-size and does not depend on these finite checks.
