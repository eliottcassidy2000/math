# Inversion decouples the counter for every abelian affine cover

The [two-rung permutation-core timer](automorphism-tower-cyclic-permutation-cover-two-indecomposable-rungs.md) uses a cyclic unit cover. Its affine decoupling does not depend on a cyclic lift or a primitive unit. Here is a larger no-go class.

Let D be any finite abelian group of odd order, Q any finite abelian group, and π:Q→Aut(D) an action with image U containing inversion −I. Put E=D⋊Q and H=D⋊U, so E→H is the affine projection. Then
```
Aut(E) = D ⋊ {(t,η)∈Aut(D)×Aut(Q): t π(q) t⁻¹=π(η(q))}.
```
The projection of the displayed pair group to Aut(D) has kernel B={η:πη=π}; every element of B centralizes the translation factor. If D is cyclic, t is arbitrary and the condition reduces to η∈B, so the whole group splits as Hol(D)×B. In the cyclic case, if a complete-simple permutation core is attached through the regular affine action of H, its next full Aut group likewise splits the entire factor B off, even when Q is noncyclic.

## Proof

The derived group of E is D: the quotient and D itself are abelian, and the commutator against any q₀ with π(q₀)=−I realizes −2 on D, which is bijective. An automorphism thus gives a pair (t,η) as stated and a crossed homomorphism c:Q→D after removing the obvious lift (t,η). Since Q is abelian, applying the cocycle identity in both orders at q₀,q gives
```
2c(q)=(I−π(q))c(q₀).
```
So c is a translation conjugation and is uniquely so. This proves the formula, with no chosen generator of Q. When D is cyclic all t commute with the action, giving exactly Hol(D)×B.

For the core assertion write P=S^D and use the compatible-pair calculation of the linked timer. The derived group of H is its translation subgroup D, so any normalizer of H in the permutation group on D normalizes the regular translations. For cyclic D all such permutations are in Hol(D) and normalize H. Each (translation,t) action on E above descends to conjugation by the same affine element in Hol(D), and B descends trivially. The centralizer of H in Hol(D) is trivial: an affine map commuting with all translations is a translation, and one commuting with −I is then the identity. Hence the compatible permutation is unique for each automorphism of E. With the core attached, the result is (P⋊Hol(D))×B.

Thus merely replacing the cyclic multiplier cover by a more elaborate abelian Q does not postpone the split while the active translation is cyclic and inversion remains available. The formula leaves a sharper option for noncyclic D: the action on D and the update on Q may be coupled through a genuinely nontrivial compatibility group. Removing inversion or making Q nonabelian also leaves this argument outside its hypotheses. No universality statement follows.
