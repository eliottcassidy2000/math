# An always-infinite two-generator halting compiler for abstract Aut stabilization

Combine [Weil's integral lamplighter tower](https://github.com/eliottcassidy2000/math/blob/06adc9378cb1390ac11b6645787a08890a8d0670/research/weil-halting-complete-affine-wrap-lamplighter-omega.md) with the [intrinsically separated dyadic rail](https://github.com/eliottcassidy2000/math/blob/788795daef555132a75aa0919f2dac74c80c2773/research/littlewood-halting-two-supplied-generators-infinite-centerless.md). The lamplighter's finite wrap is replaced by an infinite quotient of the same marked seed.

**Result.** Both seeds in the family are two-generated, supplied on named generators with a uniform decidable word problem, centerless and metabelian. Every rung is countably infinite. If the machine halts, the first complete rung and first adjacent abstract repeat are both 1. If it never halts, all finite ordinary automorphism rungs are pairwise nonisomorphic and the first complete rung is ω. This detects **abstract** stabilization as well as canonical finite completion. It does not produce finite multiplication tables.

## The projection that retains an infinite rail

Keep the nonhalting seed L=Z[X,X⁻¹]⋊⟨t⟩ of Weil, where t acts by X and a is translation by 1. For an observed halt at step h, choose an odd prime p and primitive u mod p, with u≠2, so evaluation at u does not kill any nonzero normalized Laurent polynomial from words of length ≤h in a,t. Such a pair is effectively found by Weil's root-count argument: after clearing powers of X, use a prime larger than all coefficient magnitudes and with more primitive roots than the sum of the finitely many polynomial degrees plus one. Exclude u=2 in that count. In particular u≠1 when p>3. No assertion about a fixed integer being a primitive root is used.

Use the **joint** evaluation map of Laurent polynomials
     
    P ↦ (P(2), P(u) mod p) ∈ Z[1/2] ⊕ F_p.
     
It is surjective: each component is individually surjective, and the ideals (X−2) and (p,X−u) in Z[X,X⁻¹] are comaximal because u−2≠0 mod p. Thus the new seed is the marked quotient J=(Z[1/2]⊕F_p)⋊⟨t⟩ with joint action (2,u), marked by a=(1,1) and t. The t-exponent is kept as a full integer, not reduced modulo p−1. This group is infinite and centerless: the 2-action is faithful on the cyclic acting group, and neither 2 nor u fixes a nonzero translation on its rail. It is metabelian.

Decide a word of length ℓ by simulating ℓ steps, using the relevant quotient if a halt has been seen, or L if not. A future halt at h>ℓ selects a compatible pair (p,u), so earlier answers are preserved. Nontriviality from the integer t-exponent always persists; nonzero Laurent polynomials survive by the root exclusion on the second rail. The dyadic rail does not need to reconstruct the whole polynomial by itself.

## First ordinary Aut of the halting seed

Reuse the full-automorphism argument for the two rail construction, with 3 replaced by u only on the field rail. Translations are characteristic as the centralizer of the derived subgroup. The field rail is the torsion subgroup of the translations; possible off-diagonal additive maps into it are scalar multiples of reduction mod p. Compatibility with the t-action forces the quotient sign to be positive (2 does not intertwine with 1/2) and then annihilates every mixed map because u≠2. Independently invertible scalar actions on the two rails all work. A shift of the t generator is arbitrary and can be supplied by a unique translation conjugator, because 1−2 and 1−u are invertible in their respective modules. Thus
     
    Aut(J) = (Z[1/2] ⋊ (±2^Z)) × (F_p ⋊ F_p^×).
     
This product is complete. Its characteristic translation subgroup still separates the two rails by torsion. Equivariance forces identity on the full scalar quotient using the invertible diagonal maps, and applying the independent scalar (1,−1) kills any remaining mixed map. A cocycle is inner because comparing with the central scalar (−1,−1) gives a translation conjugator by dividing by 2, which is legal on both rails. The quotient actions are faithful, so the center is trivial. The seed J is not abstractly isomorphic to this first rung: the quotient by the characteristic translations is infinite cyclic in the seed and has nontrivial torsion in the first rung. Therefore both stopping tests first fire there.

If no halt occurs, apply the linked integral-lamplighter tower calculation. Its infinite, centerless finite rungs are distinguished by the order of the maximal finite normal sign subgroup of the linear quotient, and their common union completes at ω. No change was made to that side of the proof.

The extra rail changes the input and every rung's cardinality on the halting branch while preserving the two supplied names. It supplies a sharp two-generator model without a separate non-solvable padding group. Finite-word observations still cannot be converted uniformly into an explicit finite presentation: a finite presentation for the halting seed exists, while the nonhalting integral lamplighter is not finitely presented, but this contrast alone is not a decision procedure. The claimed result uses only the uniform word problem and ordinary Aut.
## Fixed finite-quotient test and its exact oracle cost

The nonhalting lamplighter has abelianization Z² (augmentation on translations plus the shift exponent). The halting quotient has abelianization Z: multiplication by 2−1 on the first rail and by u−1 on the field rail is surjective, so all translations are commutators. Consequently the one fixed finite quotient C₂² exists exactly on the nonhalting branch. A uniform algorithm even enumerating finite quotient types from the supplied word problems would therefore semidecide nonhalting. This is a quotient-map obstruction, not an assertion that checking a given finite panel of identities is hard.

Conversely a halting oracle suffices to enumerate all finite quotient types on both branches. In the halting branch recover h and its finite field, giving an ordinary finite presentation of J. In the nonhalting branch, to test any finite candidate and any ordered generator images a,t, check generation and pairwise commutation of all t-conjugates of a. There are only ord(t) distinct conjugates in that finite candidate; pairwise commutation defines exactly the required homomorphism from the integral lamplighter. Thus the oracle cost is exactly the halting degree in this family, even though every individual word problem is computable.
