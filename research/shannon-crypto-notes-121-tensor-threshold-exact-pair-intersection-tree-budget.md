# Tensor threshold subspaces: exact pair overlap and tree correction

Source [000121](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000121-perfect-encodings-beyond-log-depth/README.md) motivates leaving a small tensor subspace to discard jointly. Here is a standalone multilinear dimension theorem, not an encoding or secure computation procedure.

Let V be N-dimensional over any field. For W≤V and 0≤r≤k define J_r(W)≤V^(⊗k) as the sum of tensor subspaces requiring slots in W on any r-element subset of the k slots, and allowing all V in the other slots. Choose a basis adapted to W. Then J_r(W) has basis words with at least r W-basis letters; hence exactly
    dim J_r(W)/N^k = P(Bin(k,p)≥r), p=dim W/N.
This is independent of a complementary choice, since the subspace was defined intrinsically.

For W,U arbitrary, choose a common adapted basis by taking a basis of intersection, extending separately to W and U, then completing V. Write p=dim W/N, q=dim U/N, c=dim(W∩U)/N. Under the uniform basis-word count, each slot contributes indicators (X,Y) with probabilities c,p−c,q−c,1−p−q+c at (1,1),(1,0),(0,1),(0,0). Therefore
    dim(J_r(W)∩J_s(U))/N^k = P(ΣX≥r, ΣY≥s)
exactly, with iid pairs across slots. This four-cell multinomial law retains the overlap, not only the two binomial tails.

At fixed p,q the intersection dimension is nondecreasing in c on its feasible interval. To prove it, increase c while holding p,q constant one slot at a time. Condition on the other k−1 counts (a,b). The derivative of the joint threshold event with respect to this slot's c is
    [1_{a+1≥r}−1_{a≥r}][1_{b+1≥s}−1_{b≥s}] ≥0.
Replace slots successively. Thus greater linear overlap reduces the joint discarded dimension. In particular for disjoint W,U and r+s>k their threshold spaces have zero intersection; at r+s=k, intersection dimension exactly binom(k,r)(dim W)^r(dim U)^s. This is an actual degree-two versus majority threshold transition, not an assumption that tensor subspaces are independent.

## Multiple charts without a common adapted basis
For arbitrary W_i put D_i=J_(r_i)(W_i). Even when three or more W_i do not admit a simultaneous coordinate basis, the pair formulas yield a rigorous global improvement:
    dim Σ_i D_i ≤ Σ_i dim D_i − max_T Σ_{ij∈T} dim(D_i∩D_j),
where T runs over spanning trees on the named charts. Root a tree and add subspaces in parent-before-child order; the intersection of each new subspace with the earlier sum contains its intersection with its parent. Summing the dimension identity and maximizing over trees proves the inequality. Hence a guaranteed retained quotient dimension follows by subtracting the right side from N^k. This corrects the naive sum of discard dimensions by every available pair overlap that can be joined in one tree. The correction is not asserted sharp for arbitrary triple arrangements; common adapted bases or actual triple intersections can improve it.

## Archive and peer connection
- [decimal-zero-run-finite-quotient-return.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/decimal-zero-run-finite-quotient-return.md)
- [balanced-quotient-games-for-book-repair.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-quotient-games-for-book-repair.md)
- [adaptive-lies-quotient-two-three-repair.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-lies-quotient-two-three-repair.md)
Decimal zero-run returns require a multi-bit packet rather than isolated tests; balanced quotient games share a width but retain independent page ownership; two/three-lie repair keeps the target in its syndrome quotient until eliminating ties. Here low-dimensional tensor losses combine through a true pair-intersection probability and a named tree correction without assuming a common coordinate frame. Peer's just-reported universal odd-width six-chart bank distinguishes the nilpotent layer from ordinary determinant tests; our two-subspace calculation similarly uses an actual intersection carrier rather than simply summing rank defects. For a given integral lattice, additional Smith or torsion data must still be checked. No global arithmetic or encoding theorem is asserted.
