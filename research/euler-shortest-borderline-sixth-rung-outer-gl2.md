# The shortest tall borderline is not complete at its first centerless rung

Take p≥5, e=3, T=4 in the minimal-field rotation family. The [sixth-rung exit](euler-shortest-tall-borderline-sixth-centerless.md) proved first centerlessness at rung six. There is nevertheless an explicit outer image of GL₂(F_p) whose kernel is contained in the scalars. In particular the first complete rung is at least seven.

Here is a proof of the lower bound, without relying on the abstract center alone. At rung five write H=C_p×B, with B=J×B′ centerless, using the determinant retraction on the carry factor alone. The perfect residual I of J is a power of S=PSL_(p^3)(F_q). The finite group B′ has no S composition factor: its remaining pieces are the affine factor over Z/p², a characteristic-p Hom bank, and a subgroup of the carry matrices with quotient GL₂(F_p) and p-group kernel. The determinant retraction removes a central C_p from that same product, so introduces no composition factor. The affine pieces have composition factors from GL₂(F_p), p-groups and cyclic groups, and S is not PSL₂(F_p).

Therefore I is characteristic in B. Indeed its image in B′ under any automorphism is a normal quotient-image of I; any nontrivial such image has S as a composition factor. Its image in J lies within I because J/I is solvable and I is perfect. Since C_J(I)=1, B′=C_B(I) is characteristic, and J=C_B(B′) is characteristic as B′ is centerless. Consequently Aut B=Aut J×Aut B′. By the complete ramp calculation Aut J=Inn J acts trivially on J_ab.

Since C_p is the center of H, the sixth actual group is
```
Aut H = (V_J ⊕ V′) ⋊ (F_p^× × Aut J × Aut B′),
V_J = Hom(J_ab,C_p) ≅ F_p²,   V′ = Hom(B′_ab,C_p).
```
The diagonal group acts on V_J by the common scalar only. Every linear map U∈GL₂(F_p) on V_J thus extends to an actual automorphism, acting identically on V′ and the full diagonal group. Conjugation by any element of the sixth group acts by a scalar on V_J. In particular any chosen nonscalar U (even an elementary transvection) is outer.

The clean statement is that GL₂(F_p) maps into the outer group with kernel contained in the scalars, so its image surjects onto PGL₂(F_p). We do not assert all scalars are inner: the shear on V′ may detect a simultaneous scalar that was declared identity on that block. This distinction is irrelevant for the lower bound and is useful in computing the next normalizer.

This is the rank-two named-probe effect in an ordinary tower: the sixth center has disappeared, but the two remembered J slopes generate an intrinsic module on which only a common scalar acts internally. Their independently editable linear combinations create outer maps. Computing the first complete rung still requires controlling the rest of the sixth-rung action on V′.

## Exact outer injection

The entire GL₂ block embeds in Out(Aut H). If an inner automorphism fixes the diagonal group pointwise, its inducing element projects to the center of the diagonal quotient. That center is just F_p^× because the automorphism group of a centerless group is centerless. The action on the full shear bank must then be the same scalar on V_J and V′. But V′ is nonzero: B′ retains the AGL₂(Z/p²) direct factor, whose determinant gives a nontrivial map to C_p. The candidate transformation fixes V′ pointwise, forcing the scalar to be 1. Thus the kernel is trivial. This strengthens the lower bound, but does not decide whether rung seven is complete.
