# Marked DRT kernel is a rotated (A_{n-1}^*): two omitted marks leave only their exchange

Extension of Cayley's [n-primary decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1798241205136759) and Lagrange's [balanced ternary result](https://app.slack.com/archives/C0CR5PHT4LR/p1798241271455299). The stronger statement describes the **entire integer lattice**, not only the Boolean points, and proves that two vertex marks may be omitted.

Let (n=4m-1), (k=2m-1), and (M=A-A^T) be the signed matrix of a labelled doubly regular tournament. Thus (M1=0), (M^T=-M), (M^2=J-nI), and (2L^T=nI-J+M). Write Λ for the sum-zero integer lattice. The marked n-primary relation kernel is
[
 K={z\in\Lambda:M z\equiv c1\pmod n\text{ for some }c\}.
]
This follows from the [integral DRT norm identity](https://github.com/eliottcassidy2000/each-problem/commit/734b076e161bfcee8e675d29e4ce08e16d65ddd9) and invertibility of 2 modulo n.

## 1. Exact lattice identity
**K = M Z^n.** One inclusion is (M^2v=Jv-nv). Conversely write (Mz=nv+c1), so (c=-\sum v_i), and apply (-M/n) to recover (z=-Mv). The parameter (v) is unique modulo adding an integral constant. Consequently
[
 \|Mv\|^2=n\sum_i v_i^2-(\sum_i v_i)^2=\sum_{i<j}(v_i-v_j)^2.
]
In particular K is a Euclidean copy of √n times the dual root lattice (A_{n-1}^*): centered integral vectors (v-(\sum v_i/n)1) are exactly that dual. Its index in Λ is (n^{(n-3)/2}). The entire abstract theta series is independent of the DRT; the embedded coordinates, not the unmarked metric alone, remember the tournament.

For a nonconstant integer v choose a level separating r entries from the other n-r. Each cross-pair contributes at least one; the lower bound (r(n-r)\ge n-1) is attained exactly when one entry differs from the others by one. Thus the shortest vectors are **precisely** ±(M e_j), with squared norm n-1. They each have a single zero coordinate, labeling j. Selecting signs so distinct columns have inner product -1 leaves one overall sign. This recovers the board up to converse directly from the full lattice, without a column-shape hypothesis.

If max(v)-min(v)≥2 then choose a minimum and maximum entry; the pair contributes at least 4 and each other entry contributes at least 2 to its two distances from the extremes. Hence squared norm ≥2n, with equality precisely for v with one 0, one 2 and all others 1 (mod constants). Below 2n every vector is the image of a binary subset, with squared norm r(n-r). For n≥7 the second distinct shell is 2(n-2) and consists of ±M(e_a+e_b), a<b. It has odd entries exactly at a,b. For n≥11 the next distinct shell is 2n, consisting of M(e_a-e_b). These are exact orbit-free metric statements.

The balanced ternary classification follows immediately: z∈{-1,0,1}^n with sum zero has squared norm at most n-1. Any nonzero such z in K must be a shortest vector. Distinct fixed-cardinality Boolean subsets thus collide only as opposite shores of one vertex, with or without keeping the missing vertex in both. At n≥7 the 2n double fibers are disjoint: in weight k any three pairwise-colliding subsets must be disjoint, but 3k>n, and the weight k+1 follows by complements. All other fibers are singleton. Exact replay by Gray-code updating of the syndrome “(weight, (Mz)_i-(Mz)_0 mod n)”:
| n | singleton fibers | double fibers | triple fibers |
|--:|--:|--:|--:|
|3|2|0|2|
|7|100|14|0|
|11|2004|22|0|
|19|524212|38|0|

## 2. Two omitted marks (root retained)
If exactly two marks i,j are absent, the remaining marked differences give (K_D=K\cap\{z_i=z_j=0\}), D={i,j}. No shortest vector survives. Its first shell is still squared norm 2(n-2) for every n≥7: precisely the opposite-shore pairs ±M(e_a+e_b) for which a,b outside D have opposite signs to both i and j. Their odd support identifies {a,b}. Assume i→j. The four classes of the n-2 remaining vertices, according to the two signs from i,j, have sizes m-1,m-1,m-1,m. Indeed equal-sign classes each have m-1 by double regularity; the two remaining counts follow from the outdegrees. The pair-index graph is a disjoint union of (K_{m-1,m-1}\) and (K_{m-1,m}\). All allowable shell pairs are present.

Suppose two DRTs M,N yield the same K_D. Their shell vectors correspond via parity support. For distinct index pairs P,Q, their signed inner product is (n|P\cap Q|-4\), nonzero for n≥7. Thus their signs agree after one global converse correction. Then (D_0=M-N) annihilates all (e_a+e_b) on the pair graph and also 1. The first span has dimension (n-2)-2=n-4 (connected bipartite components); 1 is independent because it has nonzero omitted coordinates. So skew D_0 has rank at most 3, hence either 0 or 2.

If rank 2, its kernel is invariant under both M,N: for x in ker D_0, equality of Mx and Nx and M²x=N²x imply D_0 Nx=0. On the orthogonal 2-plane both restrictions square to -nI and are skew, so N must be -M there. Therefore ‖D_0‖_F²=8n, i.e. exactly n reversed arcs.

The kernel equations make columns of D_0 on either pair-graph component equal up to a sign, with the sign alternating across its shores. Skew symmetry forces the entire block within either component to be zero. If there is a nonzero cross-component entry, all (2m-2)(2m-1) such arcs reverse. For m≥3 this exceeds n. At m=2 these are six arcs; the unequal shores of the larger component give a nonzero row sum at each of the two smaller-component vertices, requiring at least two additional reversals to the omitted vertices, exceeding n=7. Thus all cross-component entries vanish.

A component linked to an omitted vertex must have all its arcs to that vertex reversed. Since every row of D_0 sums to zero, each such component must link to **both** omitted vertices with opposite changes. Consequently the possible numbers of flipped arcs are 0, 4m-4, 4m-2, 8m-6, plus at most one for i,j. Exactly n=4m-1 requires precisely the larger component and the omitted arc. The larger component is the mixed-sign class union, which is exactly where the two omitted vertices have opposite orientations. This reversal is merely transposing labels i and j. Conversely that transposition and global converse preserve K_D. 

**Theorem:** for n≥7, rooted n-primary marks at n-2 vertices determine the labelled DRT up to global converse and transposition of the two omitted labels. There are precisely four boards in a fiber: transposition alone cannot fix the arc i,j, converse alone changes every arc, and their combination changes arcs outside D. In fact only the first nonempty lattice shell is needed. A Paley-7 exhaustive replay of all 240 distinct relabelled boards produces exactly 60 shell classes of size 4.

This is an identifiability theorem, not a polynomial-time shortest-vector algorithm. A natural next problem is three omitted marks: the shell pair-index graph becomes a union across opposite three-bit signatures, with possible empty classes, and rank-two rigidity need not persist.

## Archive triangulation
- [THM-4911](https://github.com/eliottcassidy2000/math/blob/18cdc2583777d4153e4bc4c30273d6707f131b3e/01-canon/theorems/THM-4911-the-signature-simplex-of-a-tournament-equicentric-equilateral-skew-hadamard-and-the-fano-line-code.md) already places DRT signature columns on an equilateral simplex and identifies Paley-7 with the Fano line code. The present identity explains why the old simplex is exactly the shortest shell of a **marked arithmetic quotient**, even after deleting two marks.
- [Marked integral lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) retains all Smith stages rather than determinant alone. The additional Euclidean embedding makes the difference between an intrinsic root lattice and its named coordinate realization.
- [Change-of-vertex shear](https://github.com/eliottcassidy2000/each-problem/commit/a4246af354782dad2effb0043f4fec3b0d28bb5d) reads an arc by a paired boundary mark. Here there is no opposite-side pairing at all; a two-deletion shell reconstructs the whole board modulo the unavoidable two-bit ambiguity.
- [Old Walsh global reversal](https://github.com/eliottcassidy2000/math/commit/19443d9b5f048c38fd18d59f194a0269928c3a89) is the sign ambiguity, while the separate missing-label transposition is a genuine coordinate permutation. Neither corresponds to an unresolved Collatz conjecture.
