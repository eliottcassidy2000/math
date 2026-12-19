# Abelian padding cannot change the third twisted canonical kernel

The [third-step cocycle test](https://github.com/eliottcassidy2000/math/blob/515b5cef9a2507c1b2812c34cd9a8ede1292d9d4/research/automorphism-loop-three-step-kernel-cocycle-test.md) leaves a qualification when the shear subgroup is not characteristic. If the shear action is trivial, that qualification is unnecessary: **arbitrary finite abelian direct padding preserves the whole automorphism action on the quotient by the center**. Consequently the third canonical kernel is exactly the untwisted one whenever the first shear action is trivial, even if the split shear factor is not characteristic.

## Abelian-padding lemma

For any finite group A and finite abelian group H, identify
```
(A × H) / Z(A × H) ≅ A / Z(A).
```
The images of Aut(A×H) and Aut(A) in Aut(A/Z(A)) are equal. Inclusion of the latter image is immediate by extending with identity on H. Conversely, given β∈Aut(A×H), compose its restriction to A×1 with projection onto A to get an endomorphism f:A→A. It induces the same automorphism of A/Z(A) as β does under the displayed identification; in particular f maps the center into itself and every power of f is injective on the quotient.

Stabilize the image J=im f^n and kernel K=ker f^n. By increasing n to a multiple of the finite order of f|J, the same power f^n is a retraction onto J. Because f^n is injective modulo Z(A), K⊆Z(A). It follows that A is the direct product K×J. The map id_K×f|J is an automorphism of A and agrees with the original f modulo Z(A), proving equality of the two images. No complement to H need be invariant under β.

## Apply it to the inner mark

Take A=Aut(P) and a=Inn_P(p). Under a trivial shear action the first twisted successor is A×H and the mark is (a,0). Its image in the center quotient identifies with aZ(A). The third canonical death condition is that this class be fixed by every automorphism of A×H; by the lemma that is exactly the untwisted condition of being fixed by every automorphism of A. This uses no assumption about the later two shear actions: each later shear still commutes with its own inner subgroup, which is why the two-step criterion applies at A×H.

This strengthens the third-step statement only at a trivial first shear action. No invariance at all higher depths and no unrestricted nontrivial-action statement is claimed. In particular it does not solve the finite automorphism loop problem or imply anything about divergent Collatz trajectories.
