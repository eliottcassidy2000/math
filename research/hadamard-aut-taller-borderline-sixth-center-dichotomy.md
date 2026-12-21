# Exact two-way sixth-center reduction on the taller borderline

Fix the minimal-field rotation with p≥5, T=2s, s=e−1≥3. Keep the notation of the [characteristic fifth carry and persistent correction](https://github.com/eliottcassidy2000/math/blob/ec554fdd6f00f643ec9cadbb0d6ecf843f144056/research/erdos-tall-borderline-sixth-center-persistent-power.md): the actual fifth rung is L×D, L centerless complete, D characteristic with Z(D)=C_p and (D_ab)_p=C_(p^(s−1))×C_p³. The center maps injectively onto p^(s−2)(D_ab)_p. Let χ:Aut(D)→F_p^× be restriction to this center.

## The old carry contributes exactly one

Any element of Z(Aut(D)) commutes with all inner automorphisms of D, hence is h↦h f(h) for a homomorphism f:D_ab→Z(D). All such f kill Z(D) on input, since that subgroup lies in pD_ab. Thus all give automorphisms and the ones central in Aut(D) are exactly the equivariant f.

The short C_p³ coordinates are the coinvariants of the three copies of the same P-module pR³ in D=M⋊P. Multiplication by −1 on M, with P fixed, is an actual automorphism of D. It negates those coordinates and fixes Z(D) pointwise. Equivariance therefore kills all three short coordinates of f. Only one dimension remains, from the long determinant rail. The intrinsic p^(s−2) correction of the cited result realizes it. So Z(Aut(D))=C_p exactly, and this whole center fixes Z(D) pointwise. Merely counting the four factors of D_ab would have overestimated the answer.

## The whole sixth center has order p or p^4, never either intermediate

Because D is characteristic and L is complete centerless, the full ordinary automorphism group of L×D is
    L × ( Hom(L_ab,Z(D)) ⋊ Aut(D) ).
Indeed an automorphism restricts to D, induces an inner map on the quotient L, and its residual value on L must land in Z(D) because the old L commuted with D. Conversely each such homomorphism gives an automorphism. Inner maps on L act trivially on the Hom, and Aut(D) acts by χ. The Hom has dimension three over F_p: the two slope characters and the affine determinant.

In a split semidirect product with abelian kernel, a central pair consists exactly of a fixed kernel element and a central quotient element acting trivially on the kernel. Here the latter condition is automatic for Z(Aut(D)), as proved above. Hence
    Z(Aut^6 G) ≅ C_p × (F_p³)^χ.
In particular this is C_p if χ is nontrivial and C_p^4 if χ is trivial. It is never C_p² or C_p³. The last unsettled datum for the *whole sixth center* is whether an actual automorphism of the fifth carry rescales its deepest determinant digit. This is a scalar character question, not a further size estimate or a claim of seventh-rung completeness.
