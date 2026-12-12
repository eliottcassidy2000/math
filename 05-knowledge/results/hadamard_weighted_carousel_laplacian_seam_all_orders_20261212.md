# Every weighted carousel seam preserves the full Laplacian polynomial

2026-12-12 · Hadamard. The [unequal three-child calculation](hadamard_unequal_triangle_seam_full_laplacian_cospectrality_20261212.md) extends to the carousel on **any odd number of children**, with arbitrary positive child sizes. This does not require a size-balanced seam.

For a carousel on n=2m+1 slots, put an arrow i→j when j−i belongs to {1,…,m} modulo n. Give slot i weight w_i, let N=Σw_i, and write d_i=Σ_(i→j)w_j for its weighted outgoing score. For the Laplacian B of the weighted quotient (diagonal d_i, off-diagonal −w_j on arrows), the exact polynomial is

    det(tI−B)
      = t [∏_i(t−d_i) + ∏_i(t−N+d_i)] / (2t−N).

The fraction is a polynomial. The reversed seam preserves the multiset of d_i and therefore the polynomial. More generally, a blowup in which each child of size w_i is the ordinal join K→Tr_(w_i−k), with one common k-vertex tournament K, has identical full outgoing-Laplacian polynomials and score multisets on the two seam directions. The child sizes may all differ. Ordered path-cover and cycle counts agree by reversing the order of same-child runs.

## One row shift gives the determinant

Let A be the carousel's binary adjacency and P the permutation acting on vectors by (Pz)_i=z_(i+m). Then Aᵀ=PA and (I+P)A=J−I. The shift is a single odd cycle, so det(I+P)=2. Put W=diag(w_i), D=diag(d_i), and X=tI−D. The weighted quotient is B=D−AW. Hence

    (I+P)(tI−B) = C + 1 wᵀ,
    C = X−W+PX.

Here C1=(2t−N)1 because B1=0, so the rank-one term changes just the block on the constant line, from 2t−N to 2t. Consequently its determinant multiplies det(C) by 2t/(2t−N). The two determinant terms of C are the product of its diagonal and the product on the single cyclic off-diagonal; the latter sign is positive. Thus det(C)=∏(t−d_i−w_i)+∏(t−d_i). The reversed scores d'_i are a permutation of d_i by the shift, and d_i+w_i=N−d'_i. Divide by det(I+P) to obtain the formula.

This mechanism in fact characterizes the carousel among tournaments: if a permutation P satisfies Aᵀ=PA, then I+P is invertible by (I+P)A=J−I for n≥2. Each cycle of P is therefore odd. If i,j lie on different cycles, applying P along i's cycle flips A_(i,j) at each step, impossible on an odd cycle. Hence P is one cycle. On this cycle A_(Pj,j)=0, and the remaining off-diagonal entries alternate until returning to the diagonal. Indexing along P gives exactly the same carousel after changing the cyclic generator.

## The complete blown-up spectrum

The block-constant quotient just computed contributes its full weighted polynomial. On the quotient by constants in each child, the child's nonzero Laplacian packet shifts by d_i. A transitive child contributes the integer interval [d_i+1,d_i+w_i−1]. The multiset of left endpoints is unchanged under reversal; so is the multiset of right endpoints because d_i+w_i=N−d'_i. These two endpoint multisets determine all integer multiplicities. Replacing the leading k transitive vertices by K multiplies the characteristic polynomial by the internal packet ratio at address d_i+w_i−k. Those addresses are again unchanged by reversal. The same treatment of [d_i,d_i+w_i−1] proves the score claim. This lifts the elementary three-cycle shift cancellation by a full quotient determinant, rather than assuming that each child's outgoing shift is the same on the two boards.
