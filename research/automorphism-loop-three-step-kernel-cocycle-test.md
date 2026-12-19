# The third canonical kernel is an outer action plus a cocycle test

[Euler's two-step law](https://github.com/eliottcassidy2000/math/blob/bcf10d42a0370b0f02761c4cf0e19ee04b58d3a4/research/euler-twisted-kernel-retraction-preperiod.md) is independent of the shared-prime shear source. At the third step there is a new possible obstruction; if the first shear subgroup is characteristic, it can be isolated exactly by crossed homomorphisms. The test below is valid for every finite split twisted recurrence with that hypothesis, not just for periodic examples.

Write A=Aut(P), H=Hom(D,Z(P)) additively, with A action ρ on H, and T=H⋊A. Let a be the inner automorphism of P given by a marked element p. Define
```
J = Z(A) ∩ ker(ρ),
V = {v∈Aut(A): some u∈Aut(H) satisfies uρ(g)u⁻¹=ρ(v(g)) for all g}.
```
Then p is killed by the composite of the next three canonical maps if and only if
```
v(a)a⁻¹ ∈ J                for every v∈V,
δ(a) ∈ H^A                for every δ∈Z¹(A,H).
```
The second condition can equivalently be tested by δ([g,a])=0 for all g∈A and all δ, provided the first condition holds. Coboundaries give zero at a, so the new marked tests depend only on classes in H¹(A,H). Without the characteristic hypothesis, both displayed conditions remain necessary, but extra automorphisms of T may add tests.

## Derivation

In T the image of p is (0,a), with ρ(a)=1 since inner automorphisms fix Z(P). The center of T is H^A×J: commuting with H requires the A-coordinate to act trivially, and commuting with the section A requires its centrality and A-invariance of the H-coordinate. The next canonical image is Inn_T((0,a)). Euler's two-step calculation applied at T says that this is central in the next twisted phase exactly when every β∈Aut(T) moves (0,a) only by an element of Z(T).

When H is characteristic, any such β is determined by its restriction u on H, its quotient action v on A, and a crossed homomorphism. Explicitly every β is a product of the compatible automorphism (h,g)↦(u(h),v(g)) and a shear (h,g)↦(h+δ(g),g), with
```
δ(gg') = δ(g)+ρ(g)δ(g').
```
Conversely each of these maps is an automorphism. Comparing (0,a) under them gives respectively the two displayed tests. If both agree modulo the center separately, all their composites do as well. The necessity without the characteristic hypothesis holds because these compatible maps and shears still exist.

Since a is in ker(ρ),
```
δ(gag⁻¹) = ρ(g)δ(a),      δ([g,a]) = (ρ(g)−1)δ(a)
```
for the convention [g,a]=gag⁻¹a⁻¹. Coboundaries are (ρ(g)−1)h and vanish on ker(ρ). This proves the reformulation. More particularly, restriction of δ to Inn(P) is an A-equivariant homomorphism, so the cocycle obstruction vanishes automatically on its derived subgroup.

## What the marked hypothesis buys

If the H action is trivial and H is characteristic, then V=Aut(A), J=Z(A) and the cocycle test is vacuous. The three-step kernel then agrees with the untwisted one. But a trivial action alone does not guarantee the characteristic hypothesis: even for T=C₂×D₈ the direct C₂ can be sheared into the central involution of D₈. Its apparent independent coordinate is not a characteristic subobject.

This splits the next test into two explicit pieces: which outer actions lift compatibly with the shared shear representation, and which cocycles survive the marked commutator. It is a finite check on each class of marked kernel and not a construction of an abstract loop.
