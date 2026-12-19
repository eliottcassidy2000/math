# The disjoint-pair read has a complete binary Jordan clock

Extend the [four-case nullity law](https://github.com/eliottcassidy2000/math/blob/a92688da26b33c7bf79e7de4955dd9dcd247b3f4/research/riemann-tournament-disjoint-pair-read-mod-four.md). For n≥3 let A be the Kneser disjoint-pair operator over F₂ on m=binom(n,2) labeled arcs. Write B for the vertex–edge incidence matrix of K_n, M=BᵀB, J for the m×m all-one matrix. Then A=I+M+J. In all cases eigenvalues are only 0 and 1. The zero part is always semisimple and the live part has only blocks of size 1 and 2. Here is the exact list of zero blocks and 2-blocks at eigenvalue 1:

n mod 4 | zero blocks | 2-blocks at 1
--|--:|--:
0 | 0 | n−1
1 | n−1 | 1
2 | 1 | n−2
3 | n | 0

The rest are size-one live blocks. In particular the clean Petersen quotient at n=5 has a genuine order-two carry within its retained six-dimensional cycle space. At n≡3 mod 4 iteration is already a projection. At even n almost n independent two-step carries remain, despite nullity at most one.

Proof. The image of B is the even-sum space; ker Bᵀ is the constants. Since B1 is either zero or constant, MJ=JM=0. Also BBᵀ=(n mod 2)I+J_n. At odd n the edge space splits orthogonally into cut and cycle spaces; M is identity on the cut part and zero on the cycle part. The all-edge vector belongs to the cycle part. For n≡1 the restriction of J to the cycle part is nonzero rank one (the cycle pairing is nondegenerate) and square-zero. For n≡3 it is an idempotent of rank one there. This proves the odd rows.

At even n, M²=0 and rank M=n−2 since B is onto the even-sum space containing the constants. If n≡0, J²=0, and the all-edge vector is not a cut: a three-vertex triangle cannot have every edge crossing one cut. Consequently rank(M+J)=rank M+1 (their image and row spaces are independent). If n≡2, J is a rank-one projector, with M vanishing on its image and preserving its kernel. On that kernel M still has rank n−2, so A acts as I+M there and as zero on the projector image. This proves the remaining rows.

No claim about actual tournament arithmetic or Fermat compositeness follows from this finite readout. The table distinguishes invertibility, memory, and the return clock instead of treating them as the same test.
