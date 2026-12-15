# Counting exact repairs of a truncated Witt clock, with the marks retained

The [source-linked overlap test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/06e6ea0ce2b6e4e569b9029e5fe0baa0845c88aa/sources/heraclitus-witt-frame-marked-frobenius-overlap-digit-gate-20261215.md) distinguishes exact finite-order clocks from truncated clocks. The [repair-radius result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e8e9488ad511608a02c8610dd41e6871c274bd14/sources/witt-clock-exact-repair-radius-single-generator.md) shows that the last common consistent digit is attainable by an exact repair. Here is the size of the entire repair fiber, including the effect of prescribed fixed columns.

Let R=W(F_(p^m)), let H be the generated coefficient group of order h, and write S=R^H=W(F_(p^a)) with a=m/h. Let k≥1 and ℓ≥k. Suppose the given modulo-p^k marks are a genuine semilinear action of H on (R/p^k)^n, and let v₁,...,vᵣ∈R^n have linearly independent residues and be fixed by this action modulo p^k. A repair means an **exact** semilinear action of H on R^n reducing to the supplied one and fixing all these exact vectors. Count repairs up to equality of their marked operators modulo p^ℓ, not up to a change of basis. Then the count is exactly
`p^((m−a)n(n−r)(ℓ−k)).`
For determinant-one actions having determinant one already at the input precision, and r<n, the exact count is
`p^((m−a)(n(n−r)−1)(ℓ−k)).`
The formula includes the trivial coefficient group (all repairs are the identity). It does not require h prime to p.

## Proof and exact lifting

Finite étale module descent along S/p^k→R/p^k is effective, and the invariant module is free over the local base (see [faithfully flat descent](https://stacks.math.columbia.edu/tag/023N)). The marked columns form part of an invariant basis: their reductions remain independent over the smaller residue field. Choose a full invariant basis modulo p^k and lift it to B₀∈GL_n(R), keeping the marked columns equal to the vᵢ. Conjugate the plain coefficient action by B₀:
`T_g = B₀ g(B₀^{-1}) g.`
This is exact and keeps the marked columns. If determinant one is requested, the determinant of the invariant basis modulo p^k lies in S/p^k; correct it by rescaling one spare invariant column. Then after lifting, correct the exact determinant by a unit congruent to 1 modulo p^k on that same spare column, obtaining B₀∈SL_n(R). This lifting never divides by |H|.

Write Pᵣ for the group fixing the first r standard columns pointwise. Over each of R and S, it consists of block matrices
`[[I_r, U],[0,V]],  V∈GL_(n−r).`
Every repair modulo p^ℓ is represented by a frame B₀C with C∈Pᵣ(R/p^ℓ) and C≡I mod p^k. Indeed any other invariant frame reducing modulo p^k differs by an invariant matrix in Pᵣ(S/p^k), whose entries can be lifted to Pᵣ(S/p^ℓ); dividing by that invariant lift aligns the frame without changing the action. The same argument works in SL (correct one diagonal unit in the free block). Such a C always lifts to an exact integral frame with the marked columns, by arbitrary block lifts and the unit determinant correction if needed. Two frames in this fiber give identical operators exactly when their right ratio is in the same congruence kernel of Pᵣ over S, because the coefficient action must fix that ratio. The fixed ring at truncation is S/p^ℓ, as also seen from the Witt digits. Thus the action fiber is a right-coset space of congruence kernels.

In GL the dimension of the kernel per residue-field digit is r(n−r)+(n−r)^2=n(n−r): the upper block is arbitrary and the lower square block has any lift of the identity. In SL one free determinant unit is fixed when r<n, subtracting one. Over R each digit contributes p^m possibilities per free entry, over S p^a. Taking the quotient gives the formulas. The quotient is a description of a set, not a claim that the stabilizer kernel is normal.

If r=n, the given exact full frame B₀ determines at most one exact action. In GL it always gives that unique action. In SL it does so only if det B₀ lies in S^×. Full marking therefore has a genuine exact gate that cannot be repaired by an unmarked diagonal adjustment. For example a full frame B₀=diag(1+p^k u,1,...,1) with u whose residue is not fixed by H is standard modulo p^k, but its specified exact frame permits no determinant-one action. If H is nontrivial such a u exists.

## What survives the comparison

Finite inconsistency rules out exact agreement of the original operators; finite consistency instead determines a finite-index family of exact repairs, not a unique exact action. Each extra digit grows that family by a factor fixed by the number of *unmarked* coordinates. The count concerns unramified Witt module actions, not preservation of a named multiplication tensor, a sourced Lean hypothesis, or a global absolute-shtuka construction.
