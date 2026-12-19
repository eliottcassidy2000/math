# Both central series for an arbitrary abelian shear module

[The scalar upper-center rule](https://github.com/eliottcassidy2000/math/blob/971fbd6796d42de1124231708405c376fd5d7de1/research/euler-twisted-kernel-full-upper-center-scalar.md) relies on the action having abelian image. For a general marked center module there is a new, genuinely noncommuting test. The following gives exact central series of T=H⋊A for finite groups A and abelian H (in the twisted recurrence, H is Hom(D,Z(P)) and A is Aut(P)).

Let I be the augmentation ideal of Z[A] acting on the additive group H. Write H_j={h:I^j h=0}, with H_0=0. Define C_0=1 and
```
C_j = { a∈A : [a,A]⊆C_(j−1),   (ρ(a)−1)H⊆H_(j−1) }.
```
Then for every j≥1,
```
γ_j(T) = I^(j−1)H ⋊ γ_j(A),
Z_j(T) = H_j ⋊ C_j.
```
In particular for nilpotent A and a nilpotent augmentation action on H, the class of T is the larger of class(A) and the least m with I^m H=0. The scalar action replaces I^jH by p^(jt)H; the upper formula also recovers the previously derived scalar cutoff.

## Proof and a noncommuting obstruction

For the lower series use γ_j(A)−1⊆I^j in Z[A]. This follows by induction from `[g,h]−1=g⁻¹h⁻¹((g−1)(h−1)−(h−1)(g−1))` with the convention [g,h]=g⁻¹h⁻¹gh. Commuting the two claimed lower factors with H and A therefore gives exactly I^jH and γ_(j+1)(A): the extra [γ_j(A),H] is already in I^jH.

For the upper series, suppose the preceding center has the displayed split. In the quotient by it, an element with components (h,a) commutes with the image of H precisely when (ρ(a)−1)H⊆H_(j−1). Its commutator with (0,b) has A-component [a,b], and its H condition is precisely (ρ(b)−1)h∈H_(j−1); for example compare (h,a)(0,b) and (0,b)(h,a) after quotienting. Thus the two tests don’t cancel. The test on h gives exactly H_j. Iterating the A test gives an equivalent marked list: a∈Z_j(A), and every left-normed A-commutator of a of length s+1 must act trivially on H/H_(j−1−s), for 0≤s<j. When ρ has abelian image, commutators of positive length already act trivially, leaving just the scalar-style two tests.

Those extra tests are necessary. Take A=UT₃(F_p) acting on its natural column module H=F_p³. Then H₁=⟨e₁⟩ and a=I+E₁₂ lies in Z₂(A) and satisfies (a−1)H⊆H₁. But [a,I+E₂₃] is a nonidentity E₁₃ transvection. It acts nontrivially on H, so it is not in C₁. Consequently a is not in the second upper center of T. This is a finite marked semidirect-product testbed, not a claim that this particular module occurs in an automorphism loop.

As with scalar depth, an upper-central calculation alone neither identifies the canonical kernels at all depths nor constructs a finite loop.
