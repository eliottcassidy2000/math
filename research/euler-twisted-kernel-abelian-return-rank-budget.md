# A shared-prime shear cannot create a low-rank abelian phase

In the [primewise twisted recurrence](https://github.com/eliottcassidy2000/math/blob/a82ca0b12368ee0fb0f3a76283d4f2d4c1635caa/research/euler-twisted-automorphism-loop-primewise-reduction.md),
```
P' = Hom(D,Z(P)) ⋊ Aut(P),
```
suppose an abelian phase A occurs in a nonconstant periodic 2-sequence, with D a fixed finite abelian 2-group. Let d be the number of cyclic factors of D and d=0 if D is trivial. Then necessarily
```
rank(A) ≥ 6+2d,
distance to the next abelian phase ≥ 2 rank(A)−2 ≥10+4d.
```
This also applies when the full phase is A×L and is itself nonabelian because of L. Here abelian refers to the disappearing primewise kernel only.

**Predecessor and central shears.** If the predecessor P is abelian noncyclic then Aut(P) is nonabelian by the two opposing primary shears, so P' cannot be abelian. If P is nonabelian and P' is abelian, then Aut(P) is abelian and its action on Hom(D,Z(P)) is trivial. Thus P' is their direct product, not just a semidirect product. The [rank-six predecessor lemma](https://github.com/eliottcassidy2000/math/blob/45f86e3b00d3ca12cd6244981e468bdccf1a7c54/research/automorphism-loop-abelian-phase-rank-six.md) gives at least six generators for Aut(P) and at least two for Z(P). For abelian 2-groups, the homomorphism group has one nontrivial cyclic factor for each pair of cyclic factors of source and target; its generator rank is the product of their ranks. This yields rank(A)≥6+2d when the predecessor is nonabelian.

**Why a cyclic predecessor cannot lead to an abelian phase in a nonconstant loop.** If P=C_(2^a) with a≥2 and D has exponent≥4, then inversion acts nontrivially on the Hom factor (it contains a map of order at least four), so the successor is nonabelian. If D has exponent≤2, then the Hom factor is elementary abelian; the successor is abelian, and for D nontrivial its rank is at least two, with a repeated C₂ factor unless a=2 and D=C₂. Indeed for a≥3, Aut(C_(2^a))≅C₂×C_(2^(a−2)); one direct C₂ from this and another from the Hom factor are already repeated. Repeated equal factors cannot occur in an abelian phase of a periodic 2-sequence, since an order-three matrix automorphism on them embeds in the next phase. The small a=2, D=C₂ case gives C₂×C₂, also repeated. If a=1, the successor is (C₂)^d: this is either fixed (d=1), repeated and impossible (d≥2), or becomes trivial (d=0). When D is trivial, a cyclic predecessor of an abelian phase forces a backwards chain of cyclic phases: nonabelian predecessors give rank at least six and noncyclic abelian predecessors give nonabelian successors. The cycle would then be all cyclic, impossible by repeated order loss. The trivial group is always fixed. This proves the nonabelian predecessor assertion.

Finally A has distinct cyclic exponents because its own automorphism subgroup lies in a 2-group. By the [opposing deep shear bound](https://github.com/eliottcassidy2000/math/blob/c34869d09f162d924f46b164ae1081ff690e066c/research/euler-automorphism-abelian-phase-class-doubles.md), Aut(A) has nilpotency class at least 2rank(A)−2, and it embeds in the successor. As at each step the usual inner automorphism subgroup is still present, nilpotency class can fall by at most one. The claimed gap follows. This does not exclude kernels whose phases are all nonabelian.
