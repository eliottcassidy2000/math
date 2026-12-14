# Every size at which Frobenius can move a projective subset class

Let σ be a nonidentity Frobenius on P¹(F_Q), with fixed field F_s and order d so Q=s^d. Use the projective group PGL₂(F_Q), not the semilinear group. Then the sizes at which at least one projective subset class is moved are exactly:

| (s,d) | Moved sizes |
|---|---|
| (2,2), (2,3), (3,2) | none |
| (4,2) | 6,…,11 |
| all other pairs | 4,…,Q−3 |

This is about unrestricted subset classes. It neither supplies new five-phase Grassmann aliases nor asserts that a Frobenius-fixed orbit has a descended representative.

The [all-degree coset census](https://github.com/eliottcassidy2000/math/blob/53aeaf1e3e86dd351a49df7badd1a1c0f775fb3a/research/pgl2_frobenius_coset_all_extension_degrees_cycle_read_20261214.md) supplies small-field checks and the quadratic case. The new point is a rational one-step transfer that rules out *all* gaps after the first hit, together with an all-degree closed four-card count. The [six-card deck over F₁₆](https://github.com/eliottcassidy2000/math/blob/b5d64cdffe6ee2a8d0d05a089450c9d8a45aa3b7/research/grassmann_f16_six_card_deck_mod_four_reconstruction_20261214.md) shows why the rational transfer must be distinguished from modular reconstruction.

## A gap cannot open between a first hit and its complement

Let N be the size of any permutation carrier, G any subgroup and σ any normalizing permutation. On rational functions on r-subsets use the usual up map U, summing over deletion, and down adjoint D. On level r, DU−UD=(N−2r)I: off-diagonal insert/delete terms cancel, and the diagonal numbers are N−r and r. Thus
```
||Uv||² = ||Dv||² + (N−2r)||v||².
```
This proves injection below the middle, even after taking G-invariants. The G-invariant functions are precisely functions on G-orbits and U commutes with σ. Over C, every σ-eigenvalue multiplicity is therefore nondecreasing up to the middle and symmetric by complement. In particular, if σ moves a projective class for the first time at level k, there is a moved class at every size k,…,N−k, and nowhere else. More than existence: every nontrivial eigenspace already found at k injects at each step up to the middle, in contrast to an individual marked orbit inclusion which need not preserve its intrinsic mark.

This is the Boolean-lattice [up/down identity](https://arxiv.org/abs/1102.0368) applied on the correct orbit-function space. A concrete covariant witness is the difference of indicators of two distinct k-classes interchanged by σ (or any nonconstant vector around a longer σ-cycle); below the middle its iterated deck counts cannot become σ-invariant, since injection and commutation would then force the input invariant. Over characteristic p this norm proof does not apply. Indeed the F₁₆ signed six-deck has integral indices 1,5,10,10,5,1 in the [smaller moving-space calculation](https://github.com/eliottcassidy2000/math/blob/5f47ac0c7228e584e5a63a345de6ce05be79cf19/research/marked_ray_frobenius_six_face_detection_and_deletion_decks_20261214.md).

## Four-card count in every degree

Let δ=0 in characteristic two and 1 otherwise, and let E(u) count roots of X²−X+1 in F_u. Define T₂=s if 2 divides d and δ otherwise; T₃=s+1 if 3 divides d and E(s) otherwise. The number of moved four-card classes is
```
[Q−s + 3(δ−T₂) + 2(E(Q)−T₃)]/6.
```
Every set of four points is a cross ratio in F_Q excluding 0 and 1, modulo the six transformations permuting ∞,0,1. The ordinary orbit count is [Q−2+3δ+2E(Q)]/6, by the identity, transpositions, and 3-cycles on that domain. For the twisted average the identity contributes s−2. For a transposition or 3-cycle g, a fixed point of gσ must be fixed by g^d. If its order divides d, projective Hilbert 90 over F_Q/F_s gives s+1 fixed projective points for the twisted permutation. Subtract one excluded point for a transposition, none for a 3-cycle. If the order does not divide d, the only possible fixed points are the eigenpoints of g itself, and on them gσ fixes exactly the F_s-rational ones. After excluding the named triple these give δ and E(s), respectively. The formula follows by subtracting the two averages. This applies also to any generator of the same relative Galois group: orbits fixed by a generator are independent of that generator.

## Reading the cutoffs

Sizes below four have only one projective class. For d=2 the formula is positive for s≥5 and zero for s=2,3,4. For d=3 it becomes [s³−3s−2+2E(Q)]/6, zero at s=2 and positive thereafter. The cubic s=2 case has N=9 and complement reduces every level to at most four. For d≥4 choose a slope of full relative degree d. If its four-card orbit were fixed, σ(λ)=g(λ) for one anharmonic transformation g. Their maps commute, so the σ-orbit length of λ would divide ord(g)∈{1,2,3}, a contradiction. The remaining quadratic F₄ has N=5, the [direct/coset replay over F₉](https://github.com/eliottcassidy2000/math/blob/53aeaf1e3e86dd351a49df7badd1a1c0f775fb3a/research/pgl2_frobenius_coset_all_extension_degrees_cycle_read_20261214.md#replay) confirms no moved five-card class, and the [F₁₆ replay](https://github.com/eliottcassidy2000/abstract-structures/blob/bee20fdc922602f497a8fcbe9da146d2be28f73a/cards/marked-ray-escape/frobenius-orbit-census.md) gives blind size five and a first hit at six. With the transfer, that is enough to prove the table.

Numerical checks: (s,d)=(2,3),(2,4),(2,5),(3,3),(4,2),(5,2),(8,2) give respectively 0,2,5,3,0,2,6 moved four-card classes. The d=2 entries count moved classes, twice the number of exchanged pairs.
