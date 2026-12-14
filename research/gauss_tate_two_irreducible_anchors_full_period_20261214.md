# Two irreducible linked anchors recover the whole period matrix

[The I,D,J construction](https://github.com/eliottcassidy2000/math/commit/59736b2441b3a3acf3f0fe28bac81df27e4cb0b9) uses three symmetric perturbations to eliminate all relative diagonal signs. There is a two-perturbation replacement: replace the split diagonal D by a symmetric anchor that is irreducible at the relevant coefficient primes.

**Theorem.** Let K/ℚ_p be finite, with residue cardinality Q and fixed uniformizer π. Consider any symmetric multiplicative-period matrix of rank g in the split totally degenerate setting, with positive definite valuation matrix. There is a single choice of two fixed positive-definite symmetric integral exponent anchors I,D, depending only on K and g, such that the linked original chart and its two π-exponent perturbations recover the actual period matrix entry by entry from their full coefficient towers. In fact it suffices to retain the coefficient set
```
S = {p} ∪ {ℓ prime : ℓ | (Q−1)}.
```
Here “linked” means one common symplectic comparison on the pre-quotient frames across all three charts at each coefficient prime. It is not an inference from the original unmarked tower.

## Constructing a symmetric irreducible anchor

For each ℓ in S, work in F=𝔽_(ℓ^g) as an 𝔽_ℓ-vector space. For λ∈F× the trace pairing Tr(λxy) is nondegenerate and multiplication by a field generator θ is self-adjoint. If ℓ is odd, choose λ so the determinant is a square: relative to the trace form at λ=1 the determinant is multiplied by Norm(λ), and the finite-field norm is onto. Over an odd finite field dimension and determinant square class classify nonsingular symmetric bilinear forms, so an orthonormal basis exists. At ℓ=2 the trace form is nonalternating since squaring is bijective and the trace functional is nonzero. A nonsingular nonalternating symmetric form over 𝔽₂ has an orthonormal basis: split off norm-one vectors, and if the remainder is alternating, absorb one hyperbolic plane at a time via I₁⊕H≅I₃, with orthonormal vectors e+u,e+v,e+u+v. This proves the needed characteristic-two assertion as well. The matrix of multiplication by θ is symmetric in the resulting basis and its characteristic polynomial is irreducible. Choose the entries of one integer symmetric D by CRT to match these finitely many matrices. Adding a large multiple of (∏_{ℓ∈S}ℓ) I makes D positive definite without changing any reduction.

## Why the two anchors suffice

Subtract the action matrices of the two linked perturbed charts from the original. Their additional Kummer blocks are κ_π(g)I and κ_π(g)D. At full coefficient depth the first comparison forces the toric Lagrangian to be preserved; writing the common toric action as A, the two anchored equations are AᵀA=I and AᵀDA=D (equivalently in the transposed convention). Thus A commutes with D. The centralizer of D over ℚ_ℓ is ℚ_ℓ[D], a field, since the characteristic polynomial is irreducible modulo ℓ. Every element of this centralizer is a polynomial in symmetric D and is itself symmetric. Orthogonality now gives A²=I inside a field, so A=±I. Consequently the common comparison changes the original period-entry cocycles only by coboundaries and retains each Kummer class separately. This is the exact effect Hadamard obtained from a third perturbation, here obtained from nonsplit centralizer structure.

The ℓ=p rail recovers the entire pro-p unit factor and the positive or negative integer valuation of each entry, which injects into ℤ_p. The rails at ℓ|Q−1 recover the primary components of the Teichmüller factor. These factors exhaust K× under the fixed uniformizer decomposition. Therefore no other coefficient prime is needed.

## Finite depths: no odd loss, one sharp dyadic digit

At level N=ℓ^n, the uniformizer Kummer class is nonzero modulo ℓ by its valuation, so some κ_π(g) is a unit. The linked I anchor therefore gives the toric plane and the two anchor congruences without dividing by a nonunit. The integral centralizer of D over ℤ/ℓ^n is precisely (ℤ/ℓ^n)[D], since a cyclic vector modulo ℓ lifts to a cyclic basis. This is the length-n truncation of an unramified degree-g extension, and again every centralizer element is symmetric. For odd ℓ its only roots of x²=1 are ±1, so every finite Kummer digit is recovered. For ℓ=2 and n≥2 each root is ±1 mod 2^(n−1) (use the valuations of x−1 and x+1 in the unramified DVR, whose difference is 2), and modulo 2 the root is 1. Thus the linked pair of anchors always recovers all but at most the top digit at a positive dyadic depth n≥2.

This one-digit loss is sharp for g≥2, already on pure exponent matrices: put A=I+2^(n−1)D modulo 2^n. It is orthogonal and commutes with D. Take M=E_ii plus a sufficiently large even scalar matrix, with i chosen so E_ii does not commute with D mod 2; such i exists since the reduction has irreducible characteristic polynomial of degree g≥2. Then AᵀMA changes the top digit since DE_ii+E_iiD is nonzero modulo 2, while all anchor equations hold. Lift the new symmetric exponent matrix to an integral positive-definite one by adding a sufficiently large multiple of 2^n I. The two finite linked triples are then indistinguishable. One extra dyadic level restores any requested depth.

The shifts are actual positive exponent perturbations in this split-period comparison model. No global absolute shtuka, section estimate, or construction of these links from an unmarked tower is asserted.

## Earlier prompts

- [Klein slot-wiring obstruction](https://github.com/eliottcassidy2000/math/commit/3a18154d6e0950718328004db622774505f17321): equal scalar observers can hide the incidence that transports a local comparison.
- [Three-tape separator entropy](https://github.com/eliottcassidy2000/math/commit/d4bb74268f4a13106f66626c7e07bf876d8e3644): the same separator controls several tests, rather than buying independent compatibility.
- [Reciprocal-versus-empty pair dictionary](https://github.com/eliottcassidy2000/math/commit/0d0548524a3f0e5206a3b9b3ab95a8388acad849): a cancellation that removes labels and an involution that preserves them can have the same apparent output on a slice. Here one keeps the common comparison before taking the quotient.
