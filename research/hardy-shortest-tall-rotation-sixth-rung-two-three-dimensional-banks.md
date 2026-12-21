# The shortest tall sixth rung has two distinct three-dimensional shear banks

Take p≥5, e=3, T=4, seed at rung zero. [Euler's determinant split](https://github.com/eliottcassidy2000/math/blob/533125be4e18933b4b0334958a6f427ce461f597/research/euler-shortest-tall-borderline-sixth-centerless.md) shows the sixth rung is centerless, and [the outer-transvection test](https://github.com/eliottcassidy2000/math/blob/f73f460f8c308c7d863aa3e16ebc5fa08efef8f0/research/euler-shortest-borderline-sixth-rung-outer-gl2.md) shows it is not complete. The exact shear module at rung six is bigger than the two slope directions: it has **two banks of dimension three**, but only one carries a nontrivial companion action. This narrows the actual seventh-rung normalizer question and gives at least |PGL₃(F_p)| distinct outer classes at rung six. It does not settle whether rung seven is complete.

## The source of the other three coordinates

Let L=J×A with A=AGL₂(Z/p²). Use the [fifth-group presentation](https://github.com/eliottcassidy2000/math/blob/ac4f6c600081785ade4860027c3b498ea32dc13b/research/automorphism-tower-perfect-rotation-fifth-center-exact-borderline.md) and the [determinant retraction](https://github.com/eliottcassidy2000/math/blob/24325f11c908beaac9a30663b520092900e9a22d/research/euler-borderline-fifth-center-seam-determinant.md). Then rung five is C_p×B, where B=J×A×D₀ and D₀=M⋊P₀. Set R=Z/p² and write
```
P₀ = { (A₂,b;c,d) : A₂∈GL₂(R), c∈pR², d∈1+pR,
                       det has trivial principal p-part }.
M = (F_p³)^3 .
```
Here P₀ acts on each column of M by reduction to F=AGL₂(F_p), in its usual three-coordinate affine matrix representation. The action on the common bottom coordinate is trivial (d reduces to 1). The two-dimensional top of each column consists of commutators with linear inversion. Hence the coinvariants of M are exactly the three bottom coordinates. Also (P₀_ab)_p=0: the elimination in the determinant proof works inside P₀ itself. Upper and lower shears have determinant one and are negated by diag(−I₂,1); the root-group commutators proving SL₂ derived are in P₀; mixed elimination gives diag(a,1,a⁻¹) for all principal units a with determinant one throughout. Thus the only abelian character is the tame determinant. We have
```
(D₀_ab)_p ≅ F_p³.
```
Mixing the three M columns commutes with P₀, so Aut(D₀) acts **onto** GL₃(F_p) on this abelianization.

## Why neither complete companion can be permuted away

J has its distinguished large simple type in the perfect residual, absent from A and D₀. To distinguish A even though it shares PSL₂(F_p) with D₀, note that D₀ has **no normal subgroup isomorphic to C_(p²)²**, while A has that characteristic translation subgroup. Indeed reduce D₀ onto F via P₀, dropping M. The kernel E=M×ker(P₀→F) is elementary abelian: the matrix kernel consists of 1+pX with tr X=0. If X≅C_(p²)² were normal in D₀, its image in F would lie in the translation subgroup (the normal p-core of F). Since X∩E is elementary abelian, that image would have to be the whole translation subgroup and X∩E=pX. For an element of X, its matrix mod p is a translation I+N with N²=0. The sum of its first p powers acts as zero on M, since both p and binom(p,2) vanish mod p. Therefore pX has zero M coordinate, so X∩M=1. This contradicts the nontrivial translation action of X on M: the commutator of two normal subgroups lies in their intersection.

Thus D₀ cannot contain a direct A factor. J, A and D₀ are centerless; J and A are directly indecomposable and complete by the fourth-rung proof, so they are characteristic factors of B (uniqueness of the centerless direct factors, with no central mixing). Therefore Aut(B)=J×A×Aut(D₀).

## Actual sixth group and next test

The split C_p in rung five gives the exact ordinary successor
```
G₆ = J × A × [ (U ⊕ W) ⋊ (F_p^× × Aut(D₀)) ],
U = Hom((J×A)_ab,C_p) ≅ F_p³,
W = Hom(D₀_ab,C_p)    ≅ F_p³.
```
The first bank comes from the two J slopes **and the affine determinant**. Aut(D₀) acts trivially on U and onto the full contragredient linear action on W. The common F_p× acts by scalars on both. Every GL(U) motion extends to G₆, commuting with the existing action and fixing the other generators. Inner conjugation on U is only scalar, so this improves the lower bound to
```
|Out(G₆)| ≥ |GL₃(F_p)|/(p−1).
```
No assertion that GL₃ itself embeds in Out is needed for that bound.

Rung seven must internalize the independent changes on U while retaining the nontrivial action on W. Treating both as independent trivial columns would be incorrect. Testing the full seventh normalizer still requires the action of Aut(D₀) beyond its visible GL₃ quotient, or an intrinsic substitute. This calculation does not turn the lower bound seven into an equality.
