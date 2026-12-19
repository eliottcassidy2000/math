# Exact lower and upper central depths for cyclic-center shear actions

In the [primewise twisted recurrence](https://github.com/eliottcassidy2000/math/blob/a82ca0b12368ee0fb0f3a76283d4f2d4c1635caa/research/euler-twisted-automorphism-loop-primewise-reduction.md), suppose P has cyclic center of order p^a, the automorphism factor A=Aut(P) is a p-group, and H=Hom(D,Z(P)) is nontrivial. Write exp H=p^e. The action on H is by scalar multiplication. Let t∈[1,e] be the minimum valuation of scalar-minus-one among elements of A, capped at e. (For trivial action set t=e.) Then the twisted successor T=H⋊A has the exact lower-central terms
```
γ_j(T) = p^((j−1)t) H × γ_j(A)           (j≥2),
H ∩ Z_j(T) = Ω_(jt)(H)                   (j≥0),
class(T) = max(class(A), ceil(e/t)).
```
Here Ω_m(H) means the subgroup killed by p^m. In particular, the case of trivial shear action in the [third-step padding lemma](https://github.com/eliottcassidy2000/math/blob/9e55db72e99ccc4c2b495f623741328c25bddabe/research/automorphism-loop-abelian-padding-third-kernel-invariance.md) occurs exactly when e≤t₀, where t₀ is the uncapped action depth on Z(P). For an elementary abelian source and cyclic center it always holds.

## Proof

An automorphism of P acts on its cyclic center by a unit modulo p^a, and induces the same scalar on H modulo p^e; the action on H does not involve a change of the fixed source D. The scalar homomorphism has abelian image, so γ₂(A) acts trivially on H. Because A is a p-group, these scalars are 1 modulo p. The differences generate precisely the ideal (p^t) in Z/p^e: one acting scalar attains the minimum when the action is nontrivial. Thus [H,A]=p^t H. The second lower-central term is the direct product of this subgroup with γ₂(A). Commute once more with A to multiply the H part by p^t and advance the ordinary lower-central term by one. Commuting with H gives nothing beyond that, because H is abelian and γ₂(A) acts trivially there. This proves the first formula by induction.

A term h∈H is in Z_j(T) exactly when every j-fold commutator with T vanishes. Any nonzero such commutator stays in H, where only the scalar differences of the A coordinates act. All such products are divisible by p^(jt), and repetition of an element realizing the minimal valuation gives multiplication by p^(jt) times a unit until that power vanishes. This proves the upper-depth formula, including the case of trivial action. The contribution of H to the class is therefore exactly ceil(e/t), and the lower-term product gives the maximum formula.

In particular the marked survival height in the upper-central filtration is determined by the size of the *named element* of H and an exact scalar depth, not by the order of the shear group or by p-rank. As usual the upper-central series bounds actual canonical survival; it is not itself the canonical tower. No periodic or Collatz orbit is constructed.
