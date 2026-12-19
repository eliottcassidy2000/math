# Inner commutators reduce the third-kernel cocycle test to an intersection

Use the [third-step cocycle test](https://github.com/eliottcassidy2000/math/blob/515b5cef9a2507c1b2812c34cd9a8ede1292d9d4/research/automorphism-loop-three-step-kernel-cocycle-test.md) on A=Aut(P), I=Inn(P) and H=Hom(D,Z(P)); the action ρ factors through O=A/I. The values of crossed homomorphisms on the marked inner subgroup don't require allowing every A-equivariant map I→H. Exactly the maps that annihilate one explicit extension class can occur. In symbols, restriction has image
```
im[Z¹(A,H) → Hom_O(I_ab,H)]
 = {f : f_*[c]=0 in H²(O,H)},
```
where c is the factor set of a section O→A, projected to I_ab. Consequently the third-kernel obstruction for a marked a in I needs only the intersection of kernels of these extendable maps, tested at the orbit of [g,a] in I_ab. In particular if a∈[I,I], the cocycle obstruction vanishes for every D, regardless of which outer actions lift.

## Proof without presupposing the extension sequence

Choose a section s with s(1)=1 and write (s(u)s(v)=c(u,v)s(uv)), with c(u,v)∈I. Conjugation gives a well-defined O-action on I_ab because changing a lift composes with an inner map of I. Associativity shows the projected c is an ordinary 2-cocycle with that action. Every a∈A has a unique expression i s(u).

For δ a crossed homomorphism to H, its restriction f to I is an additive homomorphism, since I acts trivially on H. Conjugation shows it is O-equivariant. Let b(u)=δ(s(u)). Comparing δ(s(u)s(v)) by the two descriptions yields
```
f(c(u,v)) = b(u) + u·b(v) − b(uv).
```
This is exactly the coboundary condition. Conversely when it holds, define δ(i s(u))=f(i)+b(u). Multiply two expressions i s(u) using the section equation; equivariance and the equality for b show this is a crossed homomorphism. Thus the formula is exact and independent of section (changing the section changes c by a coboundary).

Finally δ([g,a])=(ρ(g)−1)f(a), so the cocycle part of the third-step test is precisely f([g,a])=0 for all g and all extendable f. If a lies in [I,I], so do all these commutators and every f kills them. This only simplifies the cocycle half: the other test, of compatible quotient automorphisms modulo the center, still matters. Sufficiency for the overall third-step test still uses the characteristic-shear assumption from the linked note. No loop or Collatz reduction is constructed.
