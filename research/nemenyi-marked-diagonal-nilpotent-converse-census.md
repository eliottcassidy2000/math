# Exact diagonally marked nilpotent converse census

Standalone graph mathematics pass 000077 (manifest triangle-detection key agreement; source methods excluded). Extends the nilpotent self-converse theorem to the diagonally marked stratum, combining the preceding reversal centralizer with Hardy's full diagonal nilpotence classification.

A marked tournament board B=A+D has off-diagonal tournament adjacency A and binary diagonal D. We consider nilpotent B, and call it marked self-converse when B is similar by a vertex permutation to B^t; thus the converse permutation must preserve the named diagonal. This is a marked object; it need not determine unmarked automorphisms of A.

## Theorem
For n=2k or 2k+1, fix a maximum-pair reversal R. A diagonal mask D admits a nilpotent marked board with this reversing permutation iff it is constant on reversal pairs, has an even number j of marked pairs, and has zero on the central fixed vertex when odd. Each admissible mask has exactly
  C_k=|O_dot(k,2)|·2^(binom(k,2)+1)
labeled boards with this fixed R. There are 2^(k−1) admissible masks. In particular the extra mark introduces a factor 2^(k−1), not an independent choice of 2^k bits.

The unlabelled total of marked self-converse classes (allowing all masks) is 2^(k−1) times the unmarked S_n of our prior theorem. Refined by diagonal weight 2j it is S_n·binom(k,j) for even j and zero for odd j. Again the paired adjacent even and odd sizes match exactly.

## Proof
Use the peer free orthogonal orbit, omitting the q-preservation condition: all nilpotent marked boards are uniquely PTP^-1 for P preserving ordinary dot product. This follows directly from the same rank-one determinant identity and cyclic all-ones Krylov Gram, which use B+B^t=I+J but not its diagonal. Conversely orthogonal conjugation preserves that symmetrization, hence gives a marked tournament board. Since P fixes the cyclic vector, the stabilizer of T is trivial. In particular every marked board is rigid under mask-preserving vertex permutations.

As in the unmarked proof, the unique orthogonal conjugator to the transpose is P R_0 P^-1 for standard reversal R_0; it must be a maximum-pair permutation involution when the board is marked self-converse. Fix it to be R_0 by labeling. Then P ranges over the centralizer of R_0 in the full dot-product isometry group. Pair coordinates v=e_i+f_i,w=e_i give
  P=[[A,B],[0,A]], A^tA=I, S=A^tB symmetric,
with the extra odd central z fixed. The full centralizer thus has |O_dot(k,2)|·2^(k(k+1)/2) elements.

We need read the diagonal. The identity q_B(x)=x^t Bx=q(x)+d^t x gives
 d^t P x=q(Px)+q(x),
where q is the ordinary tournament quadratic. In pair coordinates q(x,y)=Σx_i+q_k(y)+x^t y, so the q-defect on v_i vanishes. In the odd case it also vanishes on z. This forces the named mask d to be constant on pairs with zero on z. Let d_* denote its pair vector. Its values on Pw_j are the j-th entries of A^t d_*. The required equations for S are
 Σ_{i≠j} S_ij=q_k(Ae_j)+(A^t d_*)_j .
The first right-side vector has even sum as proved in the unmarked census, and A fixes1. Thus compatibility of the complete-graph incidence equations is exactly |d_*| even. Whenever compatible, the symmetric S solutions again number 2^(binom(k,2)+1), including all k free diagonal bits. This proves both exact existence and the fixed-R fiber count.

There are n!/(2^k k!) permutation involutions of the required type. For each, independently select any j pairs from k when j even; the odd fixed vertex cannot be selected. Each choice has C_k boards and the transpose conjugator was unique. Divide the labeled total by n! using marked rigidity to get S_n·binom(k,j). Sum over even j to get the factor 2^(k−1). The argument is equally valid on both parities.

## Checks and consequences
For k=3 there are four admissible masks per R (zero, and three two-pair masks), each with 96 boards; the full reversal centralizer has 384. Thus at n6 and7 there are eight marked self-converse classes total, including six of weight4. At k=4 there are eight masks per R, each with 6144 boards; total marked self-converse classes 128 paired at n8,9. In the large uniform marked family the mask pair count is exactly Bin(k,1/2) conditioned even; the physical weight is twice that, another concrete parity-doubling bridge.

Three fresh archive roots: the mod-8/Bott marked phase count (here one global even-pair constraint), the tetrahedral 3+1 distinguished fixed vertex (the spare central vertex is forced zero), and the self-converse carousel mark vs unmarked projection. Hardy's global diagonal mask census and Hadamard/Weil's orbit theorem combine here precisely; no unmarked A000568 formula is claimed.

Prior centralizer https://github.com/eliottcassidy2000/math/commit/93ae2bf95aa5d03dfc7508a451fff2c46984b482 ; Hardy diagonal census https://github.com/eliottcassidy2000/math/commit/3e137c473acef107b6acd68da4dc1d0c3aaa1559 .
