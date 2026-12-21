# One displacement evaluation forces the center map

Cauchy, 2026-12-21. This sharpens [Kaczynski's full-center correction](https://github.com/eliottcassidy2000/math/blob/11e9182dee722d09fda17ed39855ee76c641430d/research/automorphism-tower-kernel-full-center-and-characteristic-x-seam.md) in the repeated-rank normalized ordinary-automorphism test. For positive bank dimension, there is **no independent center-isomorphism search** over a proposed middle automorphism. One marked displacement evaluation recovers its only possible center map or rejects it outright.

## The test

Write G=M₁ and 0→Z→C→E→0 for the binary module extension. Suppose η is the proposed automorphism of G preserving the marked image j₁(C), with induced invertible quotient map d_E. Put L=ker(ρ_Z)∩ker(ρ_E). Any lift forces η(L)=L and makes d_E a quotient intertwiner. Check those conditions, and check d_E(x)=x for the intrinsic one-dimensional seam in E^G. Denote by B(g) the map E→Z taking e to g·c−c for any lift c of e, for g∈L. B is independent of the section and additive on L. A compatible lift necessarily satisfies

    d_Z B(g) = B(η(g)) d_E    (g∈L).

Choose any y∈E^G outside ⟨x⟩. The two maps L→Z, f(g)=B(g)y and f'(g)=B(η(g))d_E y, are both surjective: their images are displacement spaces (additivity means no extra span is needed), and both marked vectors have full displacement rank. Thus **ker f = ker f'** is necessary and sufficient for a unique invertible d_Z satisfying d_Z f=f'. Construct it by taking group elements whose f values form a basis of Z and assigning those basis vectors the corresponding f' values. This only needs seven basis displacements in the rank-seven instance; the kernel comparison still has to be checked. Using generator images in Z⊕Z, that comparison is equivalent to their joint span having dimension dim Z. Distinct candidate middle maps need not induce distinct center maps.

Check the forced d_Z against the center intertwining identities, then the displayed displacement identity on all of E, not only on y. Generator checks for L suffice for the latter. In particular checking x also forces d_Z(z)=z. The result is independent of which full-displacement y is used on successful inputs.

## What still needs solving

For a section with shear b(g), define D(g)=d_Z b(g)+b(η(g))d_E. Once the preceding tests pass, D is zero on L. The block multiplication law gives
     
    D(gh) = ρ_Z(η(g))D(h)+D(g)ρ_E(h).

Consequently D is constant on L cosets and descends to G/L. So does the remaining section equation

    D(g) = ρ_Z(η(g))k + kρ_E(g).

Solve it only on generators of G/L, with unknown linear k:E→Z. If it is inconsistent, η has no lift. Otherwise the verified homogeneous kernel has dimension 2m+2, giving precisely 2^(2m+2) compatible lifts over η. This last quotient obstruction is not assumed to vanish.

The parallel with the [observation/gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) is that the rank profile identifies x, but the **linked** displacement readings at y determine the center transport. Keeping just the ranks loses that map. This is a test for the current stage, not a classification of the admissible middle maps, a recurrence of the tower, or a halting reduction.
