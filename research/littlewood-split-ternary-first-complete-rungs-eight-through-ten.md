# Split ternary completion at heights eight through ten

For the split p=3,e=1 perfect-rotation family, the first complete rungs at T=8,9,10 are respectively **11,14,14** (seed rung 0). Begin with the [corrected table through seven](heraclitus-perfect-rotation-split-ternary-first-complete-rung-five.md). The extra input for these three heights is that the five-dimensional natural binary module has no outer translation cocycles. In fact the same elementary proof applies in every dimension at least four.

## Cocycle lemma

Let V=F₂^d, d≥4, and let c:GL_d(2)→V be a crossed cocycle. For a transvection t_ij=1+E_ij, its order two forces c(t_ij)_j=0. If l≠i,j, pick k distinct from i,j,l. Then t_ij and t_kl commute and
```
c(t_kl)_j e_i = c(t_ij)_l e_k.
```
Independence forces c(t_ij)_l=0. Thus c(t_ij)=a_ij e_i. The commutator t_ij t_jk t_ij t_jk=t_ik for distinct indices gives a_ik=a_jk by the cocycle identity. Hence a_ij depends just on j. If v has these values in its coordinates, the cocycle is (g−1)v on the transvections and therefore on the whole group. So H¹(GL_d(2),V)=0.

Write B_db for the one-axis group with shears F₂^d⊗F₂^b and only GL_d acting, D_db for both linear groups acting, and F_db for the complete version: D_db if d≠b, or D_dd with tensor flip if d=b. For d,b≥4, Aut(B_db)=D_db. To see this, the elementary translations are the normal 2-core; the linear normalizer preserves the full matrix algebra spanned by the first leg and therefore acts by independent changes of basis on the two legs. The remaining cocycles are inner by the lemma. In D_db the two projective simple factors identify the two matrix algebras; if their ranks differ there is no exchange, while if equal the only extra motion is the transpose. The same argument after that transpose leaves nothing further. For a two-leg group, H¹ vanishes by restricting to the first factor, applying the lemma, then using its lack of invariant vectors on the tensor. After a flip, restricting to the index-two two-leg factor gives the same conclusion. Thus a nonsquare one-axis bank completes after one Aut and a square one after two.

## The three new heights

Write F=F₄ for the earlier complete 4-by-3 bank, W=F²⋊C₂ for its complete swap group, E_d=C₂^d, and B=B₄ for the old one-axis 4-by-3 bank. All rows below omit the common J. In the first two columns, a direct odd factor is shown explicitly.

| Rung | T=8 | T=9 | T=10 |
|---|---|---|---|
| 8 | W × B × E₁ × C₃ | W × B × E₁ × C₉ | W × B × E₁ × C₂₇ |
| 9 | W × F × E₅ | W × F × E₅ × C₃ | W × F × E₅ × C₉ |
| 10 | W × F × B₅₄ | W × F × B₅₄ × E₁ | W × F × B₅₄ × E₁ × C₃ |
| 11 | W × F × F₅₄ | W × F × F₅₄ × E₄ | W × F × F₅₄ × E₅ |
| 12 | complete | W × F × F₅₄ × B₄₄ | W × F × F₅₄ × B₅₄ |
| 13 | complete | W × F × F₅₄ × D₄₄ | W × F × F₅₄² |
| 14 | complete | W × F × F₅₄ × F₄₄ | W × F × (F₅₄²⋊C₂) |

The centric transitions read the actual old state. From rung eight onward the source of binary shears has rank four: three J characters and one W character. The old B and F banks are perfect, as are the new one-axis and nonsquare two-axis banks, so they contribute no additional source bit while a center is present. An E₁ target has trivial scalar group and therefore gives a new central E₄ **before** any basis action enters. An existing odd rail contributes a further central C₂ while it shrinks. A target E₄ or E₅ gives a one-axis bank with four copies, not a fresh central bank. These rules also generate the eighth rows from the earlier 4-by-3 deposits (W arrives at the eighth round, whereas the seventh-round shear still sees the unswapped perfect F²).

All centerless factors separate by type and order, except the explicitly repeated F or F₅₄. J has its unique large simple type. F and W have small simple types GL₃(2), GL₄(2), with distinct orders; the 5-by-4 banks use GL₅(2), and the square 4-by-4 banks use only GL₄(2). The one-axis banks are directly indecomposable by their simple faithful quotient and the two-axis banks by irreducibility of the tensor module under the two linear groups. Completed wreath pairs are directly indecomposable and complete: the centerless perfect two-factor residual is characteristic, its centralizer is trivial, and its full automorphism group is already the inner wreath action. Thus the last repeated factors at T=10 are interchangeable only after they are both F₅₄, which is why the swap adds an entire round.

The earlier rungs have a nontrivial center or visibly incomplete affine bank; all later groups than the stated first hit are fixed by ordinary Aut. No all-height ternary formula is asserted; as more wreaths accumulate they change the number of available source characters.