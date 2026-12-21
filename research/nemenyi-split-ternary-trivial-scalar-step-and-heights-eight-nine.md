# At a lone C₂ the split ternary automorphism timer must spend one more rung

Take p=3, e=1 with the minimal field, and count the seed at rung zero. This checks the [split-ternary tables](https://github.com/eliottcassidy2000/math/blob/6d5c363cd1c109c8c30e11bf7706e6cab5133692/research/heraclitus-perfect-rotation-split-ternary-first-complete-rung-five.md) against the [trivial-scalar correction at T=5](https://github.com/eliottcassidy2000/math/blob/899dc4e2d1256d85b6d105ed44b4782c2a50449e/research/cauchy-split-ternary-fifth-height-first-complete-rung-nine.md). Applying the same correction to T=3 and T=7, and extending to T=8,9, gives first complete rungs
```
 T           1  2  3  4  5  6   7   8   9
 complete    5  5  7  8  9  9  12  11  14.
```
The two new heights use GL₅(2) on the five-dimensional leg; the cocycle calculation below is independent of group enumeration. Notably T=8 completes one rung *earlier* than T=7.

## Update, including binary dimension one

The initial third rung, for T≥2, is J×C₂⁴×C_(3^(T−2)); J is complete with J_ab=C₂³. Separate J and write the remaining state as a centerless deposit bank Q, a central C₂^d, and a central C_(3^a). On all states listed below, Q_ab is elementary binary. Put b=3+dim Q_ab. The centerless factors all have faithful elementary abelian normal translation subgroups, with trivial centralizers, and have no nonabelian minimal normal subgroup: a nonabelian minimal normal subgroup would have to commute with the translations. Hence the nonabelian minimal normal core of J is characteristic in the product and centralizing it recovers the other factors. Only J and Q contribute the b binary Hom sources, and no factors source a ternary Hom.

In one ordinary Aut step the old Q contributes Aut Q, and a positive a drops by one and contributes a new central C₂. At d≥2 the old binary companion contributes a centerless bank B_(d,b)=(k^d⊗k^b)⋊GL_d(2), where k=F₂ and the action is on the first factor; at d=0 it contributes nothing. But at **d=1** that same formula produces C₂^b, a new *central* bank, because GL₁(2)=1. This is not B_(b,3) or any other noncentral bank. The Hom action of Aut Q is trivial here: at any noncomplete Q in these tables the incomplete one-axis banks are perfect, and identical perfect deposits have trivial abelianization on the input step when their swap is formed. All nontrivial input Q_ab coordinates come from complete factors and are fixed. This also follows directly at every row shown below.

## Bank calculations and the new five-dimensional leg

Write F₄=F_(4,3) and F_(d,b)=(k^d⊗k^b)⋊(GL_d(2)×GL_b(2)) for the ordinary successor of a bank with d≥4 used here. For d≥4 a natural-module cocycle of GL_d(2) is principal. For t_ij=1+E_ij, its value has jth coordinate zero by t_ij²=1. For a coordinate l distinct from i,j choose k distinct from i,j,l and commute t_ij with t_kl. Equality of the two cocycle expansions forces the lth coordinate to vanish (the two differences lie on distinct axes). Thus c(t_ij)=a_ij e_i. The elementary relation t_ij t_jk=t_jk t_ij t_ik on three distinct indices gives a_ik=a_jk. This makes a_ij depend only on j, so subtracting a single principal cocycle kills every generator. No extra translation is created in these dimensions.

The linear normalizer and two-axis argument from the split tables therefore work for (d,b)=(5,4) as for (4,3),(4,4): the natural action has scalar commutant over k, a graph automorphism changes a natural module to the inequivalent dual, and an exchange is possible only for the square pair. H¹ of a two-axis action vanishes by restricting to the first factor, normalizing, and using absence of fixed vectors under that factor for the remaining values. Thus F_(5,4) is complete, whereas F_(4,4) requires exactly one extra step adding the flip. The case B_(3,3)→complete F₃ uses the already proved nonsplit four-dimensional cocycle module of the split tables.

The one-axis banks and the two-axis banks here are centerless directly indecomposable, by the simple quotient or faithful irreducible translation argument respectively (the F₃ case uses its nonsplit cocycle module: commuting direct quotients would allocate the two simple factors separately, contradicting their nonzero mixed action on the translation submodule k³⊗k³). The only repeated completed type in these tables is F₄. Its two copies merge one step later into W₄=F₄²⋊C₂, a complete directly indecomposable factor with binary abelianization rank one. W₄ is distinguished from the perfect F_(5,4) and from the flipped square type by order; its p-free composition types include no GL₅(2). The flipped square has binary abelianization rank one but differs from W₄ in order. For the unswapped one- and two-axis banks, nonisomorphism can be read in the simple factors of their quotient by the largest normal elementary abelian subgroup and its size.

## Changed and extended rows

Suppress J. Write `a:d | Q` for C_(3^a)×C₂^d×Q. A blank bank list means trivial; `S₄` is the complete square F_(4,4) with flip.

* T=3: rung 4 is `0:1 | B_(4,3)`; rung 5 is `0:3 | F₄`; rung 6 is `0:0 | F₄,B_(3,3)`; rung 7 is `0:0 | F₄,F₃`. The central step cannot be omitted.
* T=7: rung 8 is `0:1 | W₄,B_(4,3)`; rung 9 is `0:4 | W₄,F₄`; rung 10 is `0:0 | W₄,F₄,B_(4,4)`; rung 11 is `0:0 | W₄,F₄,F_(4,4)`; rung 12 is `0:0 | W₄,F₄,S₄`.
* T=8: rung 8 is `1:1 | W₄,B_(4,3)`; rung 9 is `0:5 | W₄,F₄`; rung 10 is `0:0 | W₄,F₄,B_(5,4)`; rung 11 is `0:0 | W₄,F₄,F_(5,4)`. The last ternary decrement contributed a binary dimension while the old single binary dimension expanded by the four source reads. The rectangle needs no flip.
* T=9: rung 8 is `2:1 | W₄,B_(4,3)`; rung 9 is `1:5 | W₄,F₄`; rung 10 is `0:1 | W₄,F₄,B_(5,4)`; rung 11 is `0:4 | W₄,F₄,F_(5,4)`; rung 12 additionally has B_(4,4) instead of the center; rung 13 replaces that by F_(4,4); rung 14 replaces it by S₄.

The early rows for T≤6 follow from the same update; the known T=5 correction is exactly the lone-C₂ rule. For minimality at each later rung, check the nonzero center, the extra basis motion of a one-axis bank, or the absent flip of a square two-axis bank as appropriate. This calculation only claims the specified heights; it does not assume a universal recurrence for exchanging arbitrary older deposit types.
