# Exact radical-cover multiplicities for the two Klein conductor failures

2026-12-10. Refines [the codimension-three radical cover](fermat_actual_habiro_plucker_sharp_codimension_gap_20261210.md) for its two sharp examples. A missing class is covered by exactly 2p² rank-two forms in the persistent family, and by p²+p in the anisotropic family. More precisely, they cover a fixed vector with completely different multiplicity profiles.

## Setup

Let V be four-dimensional over F_p, p odd, and identify the Klein bilinear pairing on Λ²V with the pairing into dual alternating forms using a volume element. For a codimension-three row space L let S=L^perp be the three-dimensional space of alternating dual forms. For a missing class B modulo S (a nonzero element of the annihilator of the tame span modulo S), evaluation B(x,−) lies in Sx for every x. Thus the number N_B(x) of forms in B+S annihilating x is exactly the size of the kernel of evaluation on S:
```
N_B(x)=p^(dim {A∈S:A(x,−)=0}).
```
It is independent of the nonzero missing class. No form in B+S is zero; all forms on a four-space have rank two or four. Thus for x≠0, N_B(x) counts only rank-two witnesses.

## Persistent defect one: a line inside a hyperplane

Here the restricted Klein quadratic form on L has rank one. Its radical R has dimension two and consists of decomposable vectors (or zero). The radical of its perpendicular S is the same R; its remaining rank is one. Thus the rank-two members of S are exactly R minus zero. A two-dimensional plane consisting entirely of decomposable dual two-forms is a pencil with common factor: independent generators have wedge product zero, so their two-dimensional supporting spaces meet in a line. Write the pencil as α∧span(β,γ) with α,β,γ independent.

Put H_0=ker α (dimension three) and J=ker α∩ker β∩ker γ (dimension one). For x outside H_0 no nonzero pencil member annihilates it. For x in H_0∖J one projective pencil member annihilates it; for x in J every member does. Rank-four forms do not annihilate nonzero x. Hence
```
site                         number of nonzero x      N_B(x)
outside H_0                  p⁴−p³                    1
H_0 outside J                p³−p                     p
J outside zero               p−1                      p²
zero                         1                        p³
```
Sum over nonzero x and divide by p²−1, the nonzero radical size of each rank-two form in B+S. This gives exactly 2p² such forms. In the quotient by R, the Klein chart is a split binary norm; writing the affine coset along the rank-one complementary line gives two roots in its one free transverse coordinate. Thus the witness set is also literally two parallel affine planes of size p² each. The counting proof does not require choosing those coordinates.

## Anisotropic defect two: one marked plane

Here L has a one-dimensional radical R and anisotropic binary quotient. The perpendicular S has the same radical and an anisotropic binary quotient too: in R^perp/R the Klein form is split of dimension four, and the orthogonal complement of an anisotropic binary summand is again anisotropic (use multiplicativity of the signed discriminant). Thus the only rank-two forms in S are its single radical line minus zero. Let J_2 be the two-dimensional radical of any nonzero form on that line. Then
```
site                         number of nonzero x      N_B(x)
outside J_2                  p⁴−p²                    1
J_2 outside zero             p²−1                      p
zero                         1                        p³
```
The same incidence quotient gives exactly p²+p witnesses. Geometrically this is one smooth binary norm circle (p+1 points) times the free radical coordinate. Over an even-degree extension that binary norm splits and these missing classes no longer exist; over odd-degree extensions the formula remains valid over the enlarged field.

## Higher rank

For the pulled-back four-space examples in the linked paper, all forms in S and all representatives B can be taken to be supported on that four-space. The rank-two counts are unchanged, and the multiplicity of any vector depends only on its four-space projection. Thus these two marked distributions persist without a new ambient correction. This is a classification of the sharp examples' covers, not of arbitrary codimension-three targets.
