# The exact integral liftability boundary for polarized Frobenius pencils at 2

The extra alternating type in [Hadamard’s polarized-pencil calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5413d526c0f7550fd5be4828553e7cfa2163a1b7/sources/frobenius-polarized-pencils-sharp-jordan-depth.md) is not just a convenient mod-2 hypothesis. It is **exactly the condition for lifting even one Witt level** with the polarization and self-adjointness retained in the same frame.

Let k be a finite field of size q and characteristic two, R=W(k), R_n=R/2^n, and B a fixed unimodular alternating matrix of size m. For any B-self-adjoint A_n over R_n, write M=B A_n. Self-adjointness gives Mᵀ=−M. Then the following are equivalent:

* A_n lifts to a B-self-adjoint matrix over R_(n+1).
* Every diagonal entry of M is zero (equivalently the comparison form B(x,A_n x) is alternating).
* A_n lifts to a B-self-adjoint matrix over R.

Indeed skew-symmetry allows each diagonal in 2^(n−1) R_n. In the next quotient every permissible diagonal lies in 2^n R_(n+1) and reduces to zero. Conversely lift the upper triangle arbitrarily, set the lower triangle to its signed transpose, set diagonal zero, and multiply by B⁻¹. This proof works in the fixed frame. A coordinate-free obstruction is the divided diagonal quadratic map B(x,A_n x)/2^(n−1) mod 2; it is generally not read by matrix ranks. Given one liftable A_1, at n≥2 there are q^((n−1)·binom(m,2)+m) self-adjoint lifts to R_n, but exactly a fraction q^(−m) extend to the next level. Thus most terminal self-adjoint representatives are not persistent even when their mod-2 input is liftable.

## A lift preserving the paired regular structure

If a mod-2 polarized primary system has the required alternating comparison, its cyclic Jordan strings occur in dual pairs. The cited paired normal form over the finite field can be lifted blockwise as diag(C,Cᵀ) with the standard alternating pairing. Use companion matrices for the same-primary powers; over W(k), irreducible factors can be lifted by taking products over the Teichmüller orbit of their roots in a suitable unramified extension and then taking the same powers. This preserves the primary lengths of the normal form and reduces to the original pencil. If explicit finite-field descent of the marked object has been obtained first, the same construction starts from that descended field. In the square-zero case it simply lifts the nilpotent off-diagonal block by a skew-symmetric unimodular lift of the alternating block. The characteristic-two nonalternating examples with matching Jordan ranks are therefore obstructions to polarized integral lifting, whether or not they descend as mod-2 objects.

## Prescribing all primitive jet-Gram lifts in the same frame

Fix any such integral A and any finite horizon h. For a named list V of ℓ marks, consider the alternating matrices G_j=Vᵀ B A^j V, j=0,...,h. All B A^j are skew over the torsion-free ring R because A is self-adjoint; their diagonals are zero. Suppose the marked block Krylov list (V,AV,...,A^h V) has *independent columns modulo 2*. Then any prescribed alternating lift of each of the mod-2 G_j can be achieved **simultaneously**, by changing only V and retaining its given residue.

At bit n, lift V arbitrarily, then correct it by 2^n ΔV. The new j-th Gram correction divided by 2^n is the alternating part of Vᵀ B A^j ΔV. All those rectangular evaluation rows together are surjective onto a list of arbitrary ℓ×ℓ matrices over k by the assumed independence, and taking the alternating part is surjective onto alternating matrices. Thus one linear solve at each bit achieves the requested arrays, with A and B kept fixed. Completeness of R supplies the limiting V. If the Krylov list is dependent there may be extra simultaneous constraints; e.g. A=0 forces all positive j arrays zero even if their mod-2 values would allow arbitrary lifts individually. No general compatibility of nonprimitive marked jets, global heights, or cross-prime source axioms is claimed.
