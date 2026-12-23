# 000042 — Every Type II code is a minimum-rank tournament kernel; rank-fiber Burnside

Source encounter: [pinned 000042](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000042-pke-from-mod2-mod3-prf), README opening concerning binary matrices and weight residues. Independent code geometry and tournament enumeration, not a cryptographic result.

## Exact Type II realization and all-order fiber count

For n=8k, r=n/2, every binary doubly-even self-dual code C of length n is the right kernel of exactly 2^binom(r,2) labeled tournament adjacency matrices A over F2, all of rank r and satisfying A^2=A. Conversely all rank-r tournaments with A1=0 have such a kernel. Moreover, isomorphism classes within this fiber correspond exactly to Aut(C)-orbits of an affine alternating-form torsor; different code isomorphism types cannot give isomorphic tournaments.

Proof. Set q(x)=sum_{i<j}x_i x_j (weight binomial mod 2), B=I+J its polar matrix. B is invertible in even dimension. A tournament is exactly a bilinear representative of q (check standard basis and its two-element sums). C consists of q-singular vectors and has dimension r. In any complement W choose an arbitrary bilinear representative of q|W, with prescribed diagonal and symmetrization. Extend it by forcing C to be the right radical: for c∈C,w∈W, the left mixed value is B(c,w), which then enforces q correctly. Since B pairs C perfectly with W, right kernel is exactly C. The free choices are the alternating bilinear forms on W, 2^binom(r,2). Equivalently the differences between any two extensions descend to alternating forms on V/C. For any self-dual C, 1∈C (all its words have even weight). Hence A1=0 and AAᵗ=0 since rowspace is C^perp=C. Then A²=A(A+Aᵗ)=A(I+J)=A. Conversely rank r and A1=0 give kernel C of dimension r; its vectors satisfy q=0 and B vanishes pairwise. Since 1∈C and B(c,1)=wt(c) mod2, all words even, q-singular forces weight divisible by 4, and B-isotropy is ordinary dot-isotropy on even vectors. Thus C is Type II.

The equivariant fiber is affine over Alt(V/C). For odd-order g∈Aut(C), averaging any fiber element over <g> in F2 (which has odd cardinality) produces a fixed representative. The fixed count is then 2^d_g, d_g=dim (Alt(V/C))^g. For even-order g the fixed count is zero: a nontrivial involution in its cyclic subgroup swaps some vertex pair, contradicting the tournament arrow on that pair. Hence the exact unlabeled count with kernel type C is
N(C)=1/|Aut(C)| sum_{g odd order} 2^d_g.
To read d_g, over an algebraic closure let m_lambda be eigenvalue multiplicities on V/C. Odd order makes g semisimple, and inversion exchanges dual eigenvalues. Then
d_g=binom(m_1,2)+sum_{unordered reciprocal pairs λ≠1} m_λ m_(λ^-1).
No cryptographic assumptions or secret data are involved.

## E8 and E8⊕E8: an exact 1→98 isomorphism transition
Represent E8 as all affine linear functions on F2^3. Its coordinate automorphism group is AGL(3,2), since the three coordinate functions pulled back by a preserving permutation must again be affine and the permutation is invertible. Enumerating 168 invertible linear maps times 8 translations gives odd-order elements with these multiplicities:
- identity: 1 element; m1=4; d=6;
- order3: 224 elements; m1=2, pair primitive cubics (third roots) multiplicities1; d=2;
- order7: 192+192 split between reciprocal primitive seventh-root Frobenius orbits of size3, m1=1; d=0.
Thus (64+224*4+384)/1344=1: every E8-code row-even minimal tournament is isomorphic.

For E8⊕E8, weight-four supports join every pair of coordinates in a block and never cross blocks, so its automorphism group is AGL(3,2) wr S2. The odd-order elements are exactly ordered pairs of odd-order elements (no block swap). Compute d on direct sums by adding both internal alternating invariants and the cross tensor invariant. The cross table in order (1,3,7a,7b) is
```
16  8 4 4
 8  6 2 2
 4  2 1 4
 4  2 4 1
```
Hence the exact Burnside numerator is 354041856, denominator 3612672, quotient **98**. Each isomorphism class is a 16-vertex idempotent row-even rank-8 tournament. Converse gives disjoint column-even classes; a tournament cannot have both row and column even since (A+Aᵗ)1=1. Thus 196 classes including converse for this code alone, not all order-16 tournaments.

All E8 coordinate automorphisms were enumerated (matrix invertibility / permutation orders), and the Burnside calculation uses exact integers. For E8^s in general, the weight-four component graph again yields the wreath product AGL(3,2) wr S_s. For odd-order elements all block cycles have odd length ℓ and odd-order product holonomy h; eigenvalues of that block cycle are the ℓ-th roots of eigenvalues of h (each counted with multiplicity). The same reciprocal-pair formula therefore provides a finite exact cycle-index expression for every s.

## Archive and peer links
* [Fano octonion H=7 to E8, H=23/Golay to Leech](https://github.com/eliottcassidy2000/math/commit/7207e482906555e51f7315f95ef5b63c5349bb62): the extremal code is now always literally a kernel, not only obtained from special Paley cases.
* [Gleason generators and doubling d+](https://github.com/eliottcassidy2000/math/commit/48e647ff9020be8e6e9e10422231c471094c9dd6): split between code spectrum and inequivalent tournaments within one fixed code is quantified by the affine torsor.
* [Kac carrier Galois action, E8 and all-ones Golay glue](https://github.com/eliottcassidy2000/math/commit/cb4357f5d35b4f94700953a6e1d5e5b6d3fcf631): reciprocal character pairs are the precise carrier here.
Euclid's odd/even involution census and Cauchy's intrinsic automorphism decoder motivate weighting the fixed code by the full stabilizer rather than a binary rank. This all-order construction leaves the classification of extremal Type II codes themselves open; it does not solve a general Erdős problem.
