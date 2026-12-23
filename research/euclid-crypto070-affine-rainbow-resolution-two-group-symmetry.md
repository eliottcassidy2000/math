# Affine rainbow resolution automorphisms over F7 form a very restricted 2-group
Rotation 96/223, 000070 tree e97267ab7368a0ddd63a615c4290fd8c6a584374. The source title's matrix theme motivates an exact intertwining argument in independent finite geometry.

Consider a resolution of AG(3,q) into affine-linear rainbow line spreads, one for each omitted direction plane, q odd. Each chart uses an irreducible linear map M on a 2D plane H and an affine shift, as in [the previous exact histogram](https://github.com/eliottcassidy2000/math/commit/4f00b9029848d6ea0c417ac48d345fc729af2936). Any affine symmetry induces a faithful projective action: an affine scalar or translation fixing all directions would have to fix all lines of each spread, impossible for any nonidentity such map (the preceding [order19 theorem](https://github.com/eliottcassidy2000/math/commit/1ae7b793cd7c1ef7e2d89bf8e07e7d88b427b935)).

## Theorem 1: no characteristic-order symmetry, and exact split-semismple veto
In any odd q, there is no nonidentity affine symmetry with unipotent linear part. Any affine symmetry with split semisimple linear part, other than identity, must after translation and change of basis be diag(−1,−1,1). These are necessary conditions; existence of such a symmetry is not asserted.

**Unipotent proof, even for affine maps without fixed points.** Let L be unipotent, T(x)=Lx+b. For every L-invariant omitted plane H, write ℓ with kerℓ=H and ℓ(w)=1, then ℓL=ℓ. On normalized directions w+v, L sends v to Av+c, where A=L|H, c=Lw−w. The image of a line starting at f(v)=Mv+b₀∈H has to be reduced along its normalized direction to obtain an intercept in H. The resulting intercept is
 A f(v)+b_H−ℓ(b)(Av+c),
 b_H=b−ℓ(b)w.
The spread for H must be preserved (there is exactly one), so f(Av+c) equals that intercept for every v. Linear parts give MA=AM−ℓ(b)A. Multiply right by A⁻¹ and take trace: 2ℓ(b)=0, so ℓ(b)=0 in odd characteristic. Thus A commutes with M. The centralizer of irreducible M in GL2(F_q) is F_(q²)^×, whose order is coprime to characteristic p. Since A is unipotent, A=I. But every nontrivial unipotent L in dimension3 has an invariant plane on which it acts nontrivially: take two successive vectors of a Jordan block of length≥2. Contradiction. L=I reduces to excluded nonidentity translations.

**Split semisimple proof.** The order of L is prime to p. Its power by this order is a pure translation, hence identity as a symmetry. So T has a fixed point by averaging; translate this point to the origin. For an invariant plane spanned by two eigenbasis vectors, choose the third eigenvector w of eigenvalue λ, normalizing directions w+v. L induces v↦Av/λ and intercept f↦Af. Invariance demands M A/λ=A M. Taking determinants gives λ²=1 as M,A invertible. Every coordinate eigenvalue can serve as λ, so all eigenvalues are ±1. Scalar −I impossible, and with just one −1 choose its complementary +1 plane: equation forces −M=M, impossible in odd characteristic. The only remaining nonidentity case has two −1 eigenvalues and one +1.

## Theorem 2: complete necessary group type at q7
A full affine-linear rainbow resolution of AG(3,7), if it exists, has affine automorphism group a 2-group of order dividing32, conjugate (after choosing a common affine fixed point and a fixed omitted plane) to a subgroup of
```
C16 ⋊ C2, conjugation of C16 by generator of C2 is the seventh-power map.
```
In particular every possible odd-order affine symmetry is excluded. This restriction is about the affine-linear refinement, not arbitrary rainbow resolutions.

**Proof.** By faithful projective action the group order divides |PGL3(7)|=|GL3(7)|/6, with prime factors 2,3,7,19 and 2-part32. Any element of order3 is split semisimple since F7× contains the cube roots of unity, and theorem1 excludes it. Any order7 element has unipotent linear part, excluded by theorem1. Order19 is excluded by [the previous exact orbit census](https://github.com/eliottcassidy2000/math/commit/1ae7b793cd7c1ef7e2d89bf8e07e7d88b427b935). Cauchy's theorem therefore leaves a 2-group.

The group fixes an affine point by averaging its orbit, since its order is odd-characteristic invertible, and it fixes at least one omitted plane H because the 57 plane-label orbits have powers of two sizes and total is odd. Translate the common fixed point to origin. With H as coordinate plane and ℓ(w)=1, write each group element [[A,c],[0,λ]]. Choose w shifted within H so the fixed spread has zero affine shift f(v)=Mv (possible since M invertible). Invariance of this spread entails M(A v+c)/λ=A Mv, hence c=0 and A M A⁻¹=λ⁻¹M. Determinants yield λ=±1. For λ=1, A∈F49× centralizer of M. For λ=−1, trace M=0; then the two eigenvalues of M are opposite and the conjugating matrices form a coset of its centralizer, represented by Frobenius on F49. Therefore the entire possible block-stabilizer is either F49× or F49×⋊Gal(F49/F7), embedded with axis eigenvalue determined by the coset. Every 2-subgroup lies in a Sylow2 subgroup (cyclic16, or 16⋊2 with action x→x^7). This proves the claim, including the common fixed plane requirement. No claim that the order32 group acts on a resolution; subsequent search can test its large cyclic subgroups explicitly.

## Numerical check of prime factors
|GL3(7)|=(343−1)(343−7)(343−49)=342·336·294, so |PGL3(7)| has 2-part32 and odd prime divisors3,7,19. The no19 part is independently replayable; no general finite-geometry classification is assumed.

## Connections
- [Witt fixed-field permanent lifts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/witt-fixed-field-powers-permanent-lift-gate-and-cohomology.md): distinguish the actual fixed-field action from a scalar quotient, here algebraically at one finite place.
- [Affine unit frames](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-unit-frames-as-residue-dependent-bases.md): retaining the selected active matrix matters; M is not just a rank-two number but an irreducible intertwiner.
- [Automorphism cyclic kernel saturation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/automorphism-kernel-cyclic-rail-saturation-and-isomorphism-fibers.md): actual action and marked rail matter beyond order; our bound specifies a possible subgroup, not only order32.
- Peer [HS ten-pentagon stabilizer ordinary Aut tower](https://github.com/eliottcassidy2000/math/commit/dfe2aa01c9f688aa7290b211fdf2393edca83123) retains a similarly concrete linear normalizer. Here the odd-order elements are ruled out, a distinct conditional geometry.
