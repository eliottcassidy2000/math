# Split ternary T=5,6,7 complete at rungs 9,9,12

For p=3,e=1 the corrected [short-height calculations](https://github.com/eliottcassidy2000/math/blob/a2683817abf4af7edd4165dbbf7e8f189874c23c/research/heraclitus-perfect-rotation-split-ternary-first-complete-rung-five.md), with Riemann's last-arrival correction at T=4, give 5,5,6,8 for T=1,2,3,4. The next three exact stopping times are **9,9,12**. At T=7 the old swap contributes a new Hom direction; it changes the next block type, not just its position.

## Notation and the two updates

Suppress the persistent complete factor J with J_ab=C₂³. Let B_d=(F₂^d⊗F₂³)⋊GL_d(2) and F_d=Aut(B_d), as in the earlier calculation. For d=3,4 these F_d are perfect and complete. Put W₂=F₄²⋊C₂, the swap of two identical blocks; it is complete with abelianization C₂. Write C₂^c literally for the elementary binary center, and write C_(3^r) separately.

If the binary center has dimension c>0, the next Hom bank has c target dimensions and one source for every binary abelianization direction among the existing noncentral factors. The next affine block is therefore B_{c,w}=(F₂^c⊗F₂^w)⋊GL_c(2), with w=3 from J plus one whenever W₂ is already present. Other perfect factors contribute zero. Odd ternary centers get no Hom from the groups in these tables. The automorphism groups of the cyclic/elementary central pieces are taken independently, since their orders are coprime. A scalar C₂ arriving from Aut(C_(3^r)) is not yet an affine block in that same step.

Previously deposited F₄ factors are normalized before any new F₄ arrives. For the only bank sizes here, F₄² first acquires the swap on the following rung, and W₂×F₄ is complete (nonisomorphic directly indecomposable centerless factors). These are the same factor-separation tests as in the corrected short table. J is characteristic because no other group in the tables has a nonabelian minimal normal subgroup of its socle type; the translation radicals of the affine banks act faithfully.

## Exact tables

```
rung   T=5                    T=6                    T=7
3      C₂⁴ × C₂₇              C₂⁴ × C₈₁              C₂⁴ × C₂₄₃
4      B₄ × C₁₈              B₄ × C₅₄              B₄ × C₁₆₂
5      F₄ × C₂⁴ × C₃         F₄ × C₂⁴ × C₉         F₄ × C₂⁴ × C₂₇
6      F₄ × B₄ × C₂          F₄ × B₄ × C₆          F₄ × B₄ × C₁₈
7      F₄² × C₂³             F₄² × C₂⁴             F₄² × C₂⁴ × C₃
8      W₂ × B₃               W₂ × B₄               W₂ × B₄ × C₂
9      W₂ × F₃               W₂ × F₄               W₂ × F₄ × C₂⁴
10                                                  W₂ × F₄ × B_(4,4)
11                                                  W₂ × F₄ × F_(4,4)
12                                                  W₂ × F₄ × F_(4,4)⁺
```
At T=7, rung eight's swap contributes the fourth binary source. It first matters when the next live binary center is turned into B_(4,4). That block is not another B₄.

## The equal-dimension block takes one more transpose step

Write V=F₂⁴. For B_(4,4) the translation module is V⊗V and the linear group initially acts only on the first factor. Its next group F_(4,4) has both independent GL₄ factors, and F_(4,4)⁺ adds their swap, realized by tensor transpose. The translation module is its intrinsic largest normal 2-subgroup in all three cases: the linear quotients have no normal 2-subgroups (for the swapped group a normal 2-subgroup intersecting the base trivially must commute with it, which a swap cannot). The normalizer of the first linear group is obtained by commuting with its full matrix algebra and gives the second GL₄. The normalizer of the two-factor group only adds exchange of its two simple factors: a map preserving the factors preserves each full matrix algebra and is already a pair of basis changes. After the swap is added, the two simple factors remain intrinsic as the perfect residual, and their individual preserver is the previous group, so the swapped linear group is self-normalizing.

There is no additional cocycle contribution modulo translations. H¹(GL₄(2),V)=0 by the finite derivation calculation in the linked short-height note. For the two-factor action, first make the cocycle vanish on one GL₄ factor using that calculation; the values on the other lie in fixed vectors of the first, hence vanish. Once the swap is added, first normalize the cocycle on the normal two-factor subgroup; the remaining value lies in its fixed module, which is zero. The final group is centerless and complete.

All displayed nonterminal groups either have nonzero center or have an indicated outer basis change or factor swap. The blocks B_(4,4),F_(4,4),F_(4,4)⁺ are directly indecomposable: the module is irreducible for the latter two linear actions and faithful, and in B_(4,4) the simple linear quotient forces any second direct factor into the center. None is isomorphic to F₄ or W₂, by the translation dimensions and quotient structures. Thus the last column ends exactly at twelve. This is a finite-height result, not yet a general formula in the split ternary branch.
