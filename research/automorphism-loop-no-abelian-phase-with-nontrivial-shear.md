# A nontrivial shared-prime shear source forbids every abelian phase

The [cyclic-source filter](https://github.com/eliottcassidy2000/math/blob/7dcb0e5a2ec1f36265a8192a2ef9e7ee64ff1df0/research/automorphism-loop-abelian-phase-shear-source-must-be-cyclic.md) left a possible source D=C_(2^b), b≥2, for abelian return in the twisted 2-kernel recurrence
```
P' = Hom(D,Z(P)) ⋊ Aut(P).
```
The cyclic exception can be eliminated. **If D is nontrivial, no nonconstant periodic twisted 2-kernel loop has an abelian phase.** Combined with the [odd-prime reduction](https://github.com/eliottcassidy2000/math/blob/a82ca0b12368ee0fb0f3a76283d4f2d4c1635caa/research/euler-twisted-automorphism-loop-primewise-reduction.md), the remaining shared-prime kernel questions therefore concern all-nonabelian Sylow loops. This does not exclude such loops or give a Collatz equivalence.

## Every central homomorphism is available

Assume an abelian output A in a nonconstant loop. By the [predecessor lemma](https://github.com/eliottcassidy2000/math/blob/d567ad9ec256cd634d356f51519852fc2aa74326/research/euler-twisted-kernel-abelian-return-rank-budget.md), P is nonabelian, Aut(P) is abelian, and Z=Z(P) has at least two cyclic factors. The abelian output is the direct product Hom(D,Z)×Aut(P), and its cyclic exponents must be distinct (otherwise a 3-element enters the next automorphism group). The earlier filter leaves only D=C_(2^b) with b≥2. Aut(P) fixes Ω_b(Z) pointwise, since its action on Hom(D,Z) is trivial.

The group P has no nontrivial abelian direct factor. Otherwise some cyclic group is a direct factor. C₂ would give a central involution outside Φ(P), excluded by the predecessor lemma. On a cyclic factor of order at least four, inversion would move its element of order four in Ω_b(Z), impossible.

Now any homomorphism f:P→Z is nilpotent under composition. For otherwise the stable image of f is a nontrivial central subgroup; a sufficiently large power of f, on which the restriction to that stable image is the identity, is a retraction and splits it off as an abelian direct factor. Therefore α_f(x)=x f(x) is an automorphism: a kernel element would satisfy f(x)=x^(-1), contradicting nilpotence unless x=1. Conversely every automorphism of P is central because Aut(P) centralizes Inn(P), so each is uniquely some α_f. In this register the group law is
```
f * g = f+g+f∘g
```
(up to reversing composition convention). In particular, commutation of the automorphisms forces f∘g=g∘f.

## A small central coordinate produces a repeated invariant factor

Take a smallest cyclic direct factor B≤Z with order 2^a, and write Z=B×Z_1. Since there are at least two center factors, distinct factors in Hom(D,Z) require a<b: if a≥b, all those factors have exponent b. In particular B≤Ω_b(Z), so every central map f vanishes on B (its automorphism fixes that subgroup pointwise). This strengthens the [high-power Frattini test](https://github.com/eliottcassidy2000/math/blob/323ad39da0ef2f7fc4fc9711fa00aeead00489fc/research/euler-twisted-loop-high-power-frattini-obstruction.md) for the present argument: one may use **all** central targets, not just those inside Φ(P).

Let H_B be the maps into B and H_1 the maps into Z_1, with the displayed group law. They are subgroups, they commute, their intersection is trivial, and together they give all of Aut(P). Indeed f∘g=0 whenever g lands in B; commutativity gives g∘f=0 too. Therefore the coordinate decomposition is an actual direct product, with
```
H_B ≅ Hom(P_ab,C_(2^a))
```
as an additive abelian group. If exp(P_ab)≥2^a this direct factor has a cyclic invariant factor of exponent a. So does Hom(D,Z), from the chosen center factor B. The exponent repeats in A, contradiction.

In the remaining case exp(P_ab)<2^a, every central map has image in Ω_b(Z) and every central map vanishes there. All compositions are then zero, and Aut(P) itself is the additive Hom(P_ab,Z). Since **all** cyclic center factors have order larger than exp(P_ab), this group is isomorphic to a direct product of rank(Z) copies of P_ab. It again has repeated cyclic exponents, because rank(Z)≥2 and a nontrivial finite 2-group has nontrivial abelianization. That is the second and final contradiction.

This proof uses the semidirect structure only at the abelian output and needs no candidate group census. It imposes no condition on non-split automorphism loops and no claimed connection to divergent Collatz orbits.
