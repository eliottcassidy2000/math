# Split ternary heights 8–13: first complete rungs 11, 14, 14, 16, 15, 18

For p=3,e=1 in the split rotation family, count the seed as rung zero. Build on the [corrected heights 1–7](https://github.com/eliottcassidy2000/math/blob/45a18891ebc8d994bd7792a3cdde2450c6e9861e/research/heraclitus-perfect-rotation-split-ternary-first-complete-rung-five.md): their first complete times are 5,5,7,8,9,9,12. In particular completion time is not monotone in the initial height.

## An all-rank replacement for the finite natural-module cocycle replay

For d≥4, every cocycle on GL_d(2) with values in its natural module is principal. Write t_ij=I+E_ij. The order-two relation forces coordinate j of c(t_ij) to vanish. For l≠i,j choose k distinct from i,j,l. The commuting relation of t_ij and t_kl gives
```
(c(t_kl))_j e_i = (c(t_ij))_l e_k.
```
Hence coordinate l of c(t_ij) is zero. Write c(t_ij)=a_ij e_i; the relation [t_ij,t_jk]=t_ik for distinct i,j,k gives a_ik=a_jk (multiply the affine lifts). So each coefficient depends only on its column. The principal cocycle from the vector of those column coefficients agrees on all elementary generators.

For d,b≥4 write B_db=(F₂^d⊗F₂^b)⋊GL_d(2), with action on the first axis. Its ordinary Aut is the two-axis full tensor group F_db, and that group is already complete for d≠b. If d=b the next Aut adds transpose and is complete. The same normalizer argument as the cited split calculation applies: the faithful translation module is the 2-core, the matrix commutant gives exactly the second axis, and natural and dual are inequivalent. The graph automorphism is consequently excluded. For the two-axis strip restrict a cocycle to one factor, subtract its principal part, and use the first factor's absence of invariant vectors on the second. The transpose extension is handled the same way by restricting to its two-axis subgroup. For d≠b swapping is impossible because the quotient factors are nonisomorphic; for d=b it is already included after the flip. In all these cases the indicated residual is directly indecomposable by the elementary irreducibility and faithfulness of its translation module (or simple quotient for B).

## Six subsequent heights

Notation: E_d=(C₂)^d, z_a=C_(3^a), W_db=F_db²⋊C₂ with the swap, P_dd=F_dd with both axes but no flip, S_dd the completed square tensor. Write F₄,B₄,W₄ for the previous F_(4,3), B_(4,3), and W_(4,3); the two new rectangular banks are B₅₄ and F₅₄. Products below omit the standing complete J.

Up to rung 8 the common prefix is B₄ deposited twice while the odd height is still live. In particular rung 7 is F₄² × E₄ × z_(T−6), and rung 8 is W₄ × B₄ × E₁ × z_(T−7), for T≥8. Rung 9 is W₄ × F₄ × E₅ × z_(T−8), taking z₀=1. The common W₄ and F₄ factors are retained in every row below and suppressed from the table.

| T | Residual from rung 9 onward | First complete |
|---:|:---|---:|
| 8 | E₅ → B₅₄ → F₅₄ | 11 |
| 9 | E₅z₁ → B₅₄E₁ → F₅₄E₄ → F₅₄B₄₄ → F₅₄P₄₄ → F₅₄S₄₄ | 14 |
| 10 | E₅z₂ → B₅₄E₁z₁ → F₅₄E₅ → F₅₄B₅₄ → F₅₄² → W₅₄ | 14 |
| 11 | E₅z₃ → B₅₄E₁z₂ → F₅₄E₅z₁ → F₅₄B₅₄E₁ → F₅₄²E₄ → W₅₄B₄₄ → W₅₄P₄₄ → W₅₄S₄₄ | 16 |
| 12 | E₅z₄ → B₅₄E₁z₃ → F₅₄E₅z₂ → F₅₄B₅₄E₁z₁ → F₅₄²E₅ → W₅₄B₅₄ → W₅₄F₅₄ | 15 |
| 13 | E₅z₅ → B₅₄E₁z₄ → F₅₄E₅z₃ → F₅₄B₅₄E₁z₂ → F₅₄²E₅z₁ → W₅₄B₅₄E₁ → W₅₄F₅₄E₅ → W₅₄F₅₄B₅₅ → W₅₄F₅₄P₅₅ → W₅₄F₅₄S₅₅ | 18 |

To reproduce each arrow use the triangular automorphism formula with the **input** binary character count b of the centerless part. The input W₄ supplies one above the three from J; input W₅₄ supplies one more. Completed rectangular tensors and the unmerged pair of their copies are perfect. If rank is one, the immediately produced shear bank is central E_b, not B; a live odd factor adds one further central bit and drops its odd height. If rank is d≥2, the binary part produces B_db, not a central bank. Rounds where unequal inputs become equal do not yet add the swap. W_db is complete by restricting to its characteristic perfect residual, whose two directly indecomposable factors it exchanges. The factors in the displayed tables separate by their simple composition data and order: in particular W₄, W₅₄ have different duplicated linear types from any flipped tensor in the table. B₅₄ and F₅₄ differ by the second linear factor; other listed one-axis groups with the same simple quotient as a completed factor lack at least one nonabelian type. All the earlier rungs have either a center or one of the displayed unresolved normalizer moves.

The drop from 16 at T=11 to 15 at T=12 has a concrete cause. The T=11 input still has an unmerged perfect pair when its last rank-one center is read. It generates a rank-four square tensor, which needs the extra flip. The neighboring seed has a live odd bit during that read, produces the rectangular bank instead, and does not pay for a flip. This is an ordered source–target effect, not just a scalar delay count.
