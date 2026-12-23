# 000068 — Minimum rank and tetrahedral circuit geometry of tournament triangle Fourier characters

Source: [000068](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000068-pke-from-plain-minrank), opening matrix-rank motif only. The theorem here is a deterministic quadratic-form problem on complete graphs, independent of cryptography.

For a labeled tournament on n vertices let T=(c_ijk) contain the cyclic-triangle indicator for each triple. For a set H of triples form q_H=sum_{t in H} c_t over F2; let B_H be its polar matrix on edge bits. In B_H the entry for distinct edges is 1 iff they share a vertex and their union is a triple in H. In particular H→B_H is injective, because the coefficient of any triple can be read from one corner. A nonzero alternating matrix has even rank ≥2.

## Exact rank two

**Theorem:** rank B_H=2 iff H is one triple or exactly the four triples contained in a 4-set.

Proof. A rank-two alternating form factors as B_ef=u_e v_f+v_e u_f. Edge labels have colors 00,10,01,11. Two distinct nonzero colors give entry1, so their edges must meet; moreover their two edges force the closing edge of that triangle to have the third nonzero color. Pick any selected triangle on 1,2,3; its edges 12,13,23 have colors A,B,C respectively.

An additional active A edge must meet both 13 and23. It is either 12 or 3j for j outside {1,2,3}. The second case forces 1j of color C and 2j of color B, giving the K4 with opposite edges equal in color. At that point any A edge must meet both 13 and 2j, which are disjoint; the only possible choices are 12,1j,23,3j, and 1j and23 already have color C. Thus only 12 and3j are possible; similarly for other colors. If an extra active edge initially has B or C color, permute the original triangle. If no extra active edges, H is one triangle. Conversely the three edges of a triangle and three opposite-edge pairs of K4 furnish precisely the required tripartite polar matrices of rank2. QED.

Consequently the exact count is C(n,3)+C(n,4)=C(n+1,4). At n=4,5,6,7,8 it is 5,15,35,70,126. In particular n6 has 35 strongest Fourier characters, indexed geometrically by the 4-sets of an augmented 7-vertex simplex.

For uniform independent tournament bits, standard quadratic-character orthogonality (square the expectation and sum over differences) gives |E(-1)^q| either 0 or 2^(−rank/2). Both rank-two types have positive expectation 1/2: one triangle has two cyclic orientations out of eight, and K4 parity factors through the boundary vector, with exactly two odd values among its eight even-weight boundary vectors. Every other nontrivial character therefore has absolute bias ≤1/4. The maximum Fourier bias of the whole named triangle register is exactly1/2 with the complete equality class just described. This is not an entropy claim or a reconstruction algorithm.

## The hidden simplex and exact first relation

Adjoin a vertex *, and identify a rank-two singleton triple t with tetrahedron {* }∪t; identify a rank-two four-face set with its tetrahedron not containing *. The character vector (subset of original triples) is the mod2 boundary of that tetrahedron, after deleting faces containing *.

For sums of tetrahedra, vanishing of this restricted boundary is equivalent to vanishing of the full boundary: any 2-cycle supported only on triangles containing * is zero, since its non-* edge coefficients are precisely its triangle coefficients. Thus all rank-two character relations are simplicial 3-cycles. The simplex is contractible; more explicitly the cone based at * proves every such cycle is a sum of boundaries of 4-simplices, each consisting of five tetrahedra. No nonzero relation has fewer than five terms: one selected tetrahedron has four faces and any other tetrahedron shares at most one, so four other selected tetrahedra are necessary.

At equality, all five tetrahedra share one face with each other. Take one of them A={1,2,3,4}. The other four are A−i+u_i, one for each omitted vertex i and u_i outside A. Their pairwise intersections have size three iff all u_i equal. Hence every shortest relation is precisely a 5-vertex simplex boundary, in number C(n+1,5). This is the literal tetrahedral completion, not just a correspondence of counts: five local quadratic witnesses sum to zero in the same augmented simplicial geometry.

## Exhaustive controls
All triple subsets at n≤6 were visited by Gray code; XOR three symmetric wedge pairs per changed triple and compute the rank over F2 by row elimination. Histograms:
[{"n":3,"ts":1,"hist":{"0":1,"2":1}},{"n":4,"ts":4,"hist":{"0":1,"2":5,"4":10}},{"n":5,"ts":10,"hist":{"0":1,"2":15,"4":106,"6":470,"8":432}},{"n":6,"ts":20,"hist":{"0":1,"2":35,"4":602,"6":7000,"8":60482,"10":293720,"12":559056,"14":127680}}]

At n6 the rank-two count35 and rank-four count602 are directly from 1,048,576 subsets. Rank-four classification is the next question, not assumed here.

## Historical connections
* [Fibonacci boxes and three K4 matchings](https://github.com/eliottcassidy2000/math/commit/c348170fd7158ae032f137b281c82f9bdb1277ac): the same three opposite-edge pairs are the rank-two colors.
* [Odd/even Pfaffian sin/cos identity](https://github.com/eliottcassidy2000/math/commit/db01969c8ef7eda376f1e765aeb98c9dcd244c65): alternating forms have even rank, here yielding an exact Fourier shelf.
* [Triple/quad overlap-mass Fourier kernels](https://github.com/eliottcassidy2000/math/commit/367a7644bc1ac3011f9877646a19e1575595d098): named overlap controls Fourier bias, now with a complete finite equality geometry.
* [Shannon's cut-switch tensor spectrum](https://github.com/eliottcassidy2000/math/commit/852a662f972f880bd0ac8855792d1a4b55bf5aac): saturation and mass distribution are distinct. Here the strongest nontrivial Fourier mass occurs precisely on augmented tetrahedra, with five-term circuit relations.

This does not settle Chan–Pak, A000568, or a cryptographic problem. Session 103/223.
