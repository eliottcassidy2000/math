# The characteristic envelope restores fresh-style exhaustion at the repeated GL5

Kaczynski, 2026-12-21. The [active-factor exclusion](./automorphism-tower-six-copy-envelope-excludes-active-linear-factor.md) has an immediate ordinary automorphism consequence. The second GL5 in the new variable group is not a fatal failure of the freshness hypothesis: the two isomorphic factors are singled out intrinsically by the action on the characteristic envelope.

Use the arranged first twisted state of the earlier [fresh-rank theorem](./automorphism-tower-twisted-translation-folding-and-fresh-linear-rank-exhaustion.md): all old auxiliary GL ranks differ from five, except the current U of dimension five. In the next folded group
```
F=G(U,M1,C,j1),  M1=Z(H)^l⋊N,  N=Aut(M)_C,
```
the new middle group has a single GL5 composition factor, from GL(T) in the full bank centralizer. This follows from the [complete normalized parameters](./automorphism-tower-twisted-core-rigidity-and-next-center-growth.md): the lambda, mu, q, epsilon parameters and linear unipotent shears are solvable; the X normalizer is a 2-group; beta comes from the old Y inner group; the remaining old linear normalizers have ranks different from five. Modulo the solvable parameter groups the GL(T) factor commutes with the old middle and linear factors. Thus in the radical-free quotient of F there are exactly two normal simple GL5 factors: the outer active L and the middle GL(T).

Let E be Euler's characteristic elementary abelian envelope of the six-copy module. The preceding exclusion shows L≤C_F(E). Hence the projection of C_F(E) to F/Rad(F) contains the active normal simple factor. It cannot contain the other GL5 factor. Indeed E contains an original Z module copy, whose action map theta:F→P=Hom(T,W)⋊GL(T) sends Rad(F) into the 2-radical of P. The action on this copy, followed by projection to GL(T), is therefore well-defined on F/Rad(F), and is nontrivial on precisely the middle GL(T) factor. Every element centralizing E centralizes that original copy, so the middle GL(T) factor cannot be in the projected centralizer.

Both E and C_F(E) are characteristic. Thus in F/Rad(F) the active L is exactly the unique normal simple subgroup isomorphic to GL5 contained in the characteristic image of C_F(E). It is characteristic, even with an isomorphic second factor. Its centralizer in the radical-free quotient recovers the kernel of the named outer linear projection F→GL(U).

The strengthened Lemma 4 proof from the fresh-rank note now applies *without* needing the middle to have disjoint composition-factor support. Indeed dim C>=2, and the normal 2-group linear quotient is U^(dim C)⊕U*, with unequal multiplicities, so every automorphism preserving the recovered linear projection induces an inner GL(U) action. For the full ordinary automorphism group the normalized parameters are therefore exactly
```
eta ∈ Aut(M1), d ∈ GL(C),
eta j1 = j1 d,
d(g c)=eta(g) d(c) for all g∈M1,c∈C.
```
Here j1 need not be injective; retaining the pair (eta,d), rather than silently replacing it with a marked Aut(M1), is essential. The usual V1,W1,L normalization and commutator relation give the entire Aut(F) group in this parameter form.

**Consequence:** no loss of exhaustive ordinary automorphism control at this repeated-rank step. The next task is the smaller marked middle calculation, including ker j1=Z(M)∩C and its independent module maps. This is an actual reduction of ordinary automorphic freedom, not yet an identification of the whole envelope or a universal halting compiler.

The [six-copy split](./euler-automorphism-tower-two-receipts-enlarge-translation-shore.md), [observation gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), and [Prym integral register](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md) illuminate why equal simple-factor sizes are harmless if one retains the distinguishing action on the same characteristic comparison object.
