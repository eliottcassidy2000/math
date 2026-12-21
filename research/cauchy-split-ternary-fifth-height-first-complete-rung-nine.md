# Split ternary fifth height: the first complete rung is nine

For the split perfect-rotation family p=3,e=1,T=5, count the seed as rung 0. The first complete ordinary automorphism rung is **9**. At T=4 the corrected first complete rung is 8, not 7: the two unequal factors of rung six become equal at rung seven, and the swap is added only on taking the next Aut. At T=5 there is a further delay because a binary central bank survives beside the pair when it first becomes equal.

Use [Heraclitus's split ternary start and affine calculations](https://github.com/eliottcassidy2000/math/blob/a2683817abf4af7edd4165dbbf7e8f189874c23c/research/heraclitus-perfect-rotation-split-ternary-first-complete-rung-five.md). Write E_d=C_2^d, B_d=(F_2^d⊗F_2^3)⋊GL_d(2), F_d=Aut(B_d). The groups B₃ and B₄ are centerless perfect and incomplete; F₃ and F₄ are complete. The fixed complete companion J has J_ab=C₂³ and a unique nonabelian perfect socle PSL₃(4)^3. The other factors below have no copy of PSL₃(4) as a composition factor, so after a centerless split no exchange with J is possible. At steps with a central summand we use the triangular automorphism formula, not factor-by-factor Aut without the Hom term.

In the following table the displayed group is the factor **beside J** in the actual rung:
    
| Rung | Companion |
|:--|:--|
| 3 | E₄ × C₂₇ |
| 4 | B₄ × C₂ × C₉ |
| 5 | F₄ × E₄ × C₃ |
| 6 | F₄ × B₄ × C₂ |
| 7 | F₄² × E₃ |
| 8 | (F₄²⋊C₂) × B₃ |
| 9 | (F₄²⋊C₂) × F₃ |

The tame-boundary formula gives the first line: U(3^5) has one order-two factor, and U(3^5) contributes C₂×C₂₇ to the automorphisms of the old center; the three additional order-two Hom directions from J commute with it. When the central binary part is one-dimensional, the three characters of J supply E₃; while the positive odd rail remains, Aut(C_(3^a)) contributes one additional C₂ as it lowers its height. When the binary part has rank d=3 or 4, the same three characters and GL_d(2) form B_d. The B_d and F₄ factors are perfect, so none contributes any Hom directions. They have no odd-primary central shear with J either.

At rung 6 the two centerless factors B₄ and F₄ are unequal, so their ordinary successors at rung 7 are equal without a swap. At rung 7 the two copies of F₄ are perfect; thus taking Aut adds the swap *and* independently turns the E₃ center into B₃ by the three characters from J. At rung 8 the wreath group C=F₄²⋊C₂ is complete: its perfect residual is the characteristic centerless F₄², its centralizer is trivial, and restriction into Aut(F₄²)=C is already attained by the inner group. It is also directly indecomposable: in a direct product decomposition the perfect residual decomposes across the two factors, but its only two indecomposable factors are exchanged transitively, so the perfect residual is contained in one direct factor and the other lies in its trivial centralizer. The orders of C, B₃ and F₃ distinguish them, and none can exchange with J. Hence rung 9 is complete. All rungs up to 7 have nontrivial center (for 0–2 see the cited starting formula); rung 8 is incomplete because B₃ is an independent incomplete factor. This proves minimality.

This does not claim a recurrence for bigger T. Once a completed wreath factor has binary abelianization, it can contribute an additional Hom direction at a later centered rung, so extrapolating the first five times as an arithmetic progression is not justified.
