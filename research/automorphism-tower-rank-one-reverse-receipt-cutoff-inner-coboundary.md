# Inner coboundaries close the rank-one reverse-shear exception

Kaczynski, 2026-12-21. The [two-character cutoff](./automorphism-tower-reverse-translation-cocycles-two-character-cutoff.md) originally removed the outer-bank characters using alternating forms, requiring m>=2. The [two explicit receipts](./automorphism-tower-two-reverse-character-tests-both-survive.md) and [six-copy split](./euler-automorphism-tower-two-receipts-enlarge-translation-shore.md) actually have exactly the same fixed-rank interpretation for every m>=1. A different commutator produces the missing bank displacement even when the alternating register is zero.

## Inner transport replaces the two-plane

Use the same fresh-rank state and notation. Denote the old base transvection element by p (as opposed to the newest p_new). In the split base quotient V0=F2 p_new⊕(F2 p⊕B), p is in the kernel of the outer bank action rho:Y→GL(D), while the outer bank B=V* acts on its class by p→p+b. The equivariant Hom_B(V0,D) construction supplies a crossed map q:Y→D with
```
q(p)=v ∈ V,  q(p_new)=0,   q(b_inner)=b_inner(v)u,
q(b_outer)=0.
```
This works for every v and every m>=1; it is a full crossed map even at m=1.

Take the two ordinary normalized marked automorphisms of H induced respectively by q_hat:y→q(y)y and by beta=Inn(p) on Y, fixing D and X. Both preserve the marks, because p normalizes the old mark and q kills it; both lie in the action kernel A0. Since rho(p)=1, the crossed identity gives
```
q(p y p^-1) = q(y)+(1-rho(y))q(p).
```
Conjugating q_hat by the beta lift, and subtracting q_hat, therefore gives the central displacement with u-component
```
(1-rho(y))v = b_outer(y)(v) u.
```
The lift of beta^-1 gives the same expression since the field has characteristic two and rho(p)=1. Every outer-bank character is obtained by choosing v; the result is an actual commutator in [A0,A0]. This argument does not use any alternating pair of bank directions.

Every reverse crossed map d:A→Z kills that commutator, because its restriction to A0 is a homomorphism. By the scalar endomorphism lemma this kills the whole corresponding Z-valued displacement copy (not just u). Together with the existing old-p and X swap tests, this removes m+2 of the m+4 invariant characters for **all m>=1**.

## Exact all-rank conclusion

The two explicit receipts from the preceding note are valid also for m=1. Therefore the reverse restriction image has dimension exactly two for every positive bank rank, and the common fixed center for GL_l and all reverse shears is exactly W⊗<b*+c*, old p character, B*>. Its rank is 2m+4, including the smallest rank-one case where the full next center has dimension 18 (l=4) and the visible fixed center has dimension 6. The enlarged six-copy module and its residual center are thus uniform across the entire nonempty counter range.

The structural point is that an alternating two-bank cocycle and a one-bank inner coboundary detect the same displacement direction by different mechanisms. This is precisely the kind of common image which is obscured by counting the individual registers alone. Compare [the K4 two-route repair](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md), [the Prym mixed register](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md) and [the marked atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md).

No extra assertion about characteristicity of the six-copy shore or full stabilization is needed for this uniform correction.
