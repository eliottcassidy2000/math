# All equal-block Moore-57 models need at least 30 broken matchings

Choose a root of a hypothetical degree-57 diameter-two Moore graph. In each of its 57 branches, partition the 56 leaves independently into b equal blocks, with a common proper divisor 1<b<56. A seam is broken if the branch matching does not transport these blocks as a set. **At least 30 seams are broken, for every such b.**

The [29-seam theorem](https://github.com/eliottcassidy2000/math/blob/bf9f7c51663c0c8faa7ff72e69d99ac1a5927e7c/research/moore57-approximate-block-systems-29-broken-matchings.md) leaves two profiles at equality. The [29-affected reduction](https://github.com/eliottcassidy2000/math/blob/e6df4928b9245d087e04177c7e1f610b51ac2268/research/moore57-29-clean-boundary-equality-forces-bisections.md) proves the first forces b=2; the [balanced-half exclusion](https://github.com/eliottcassidy2000/math/blob/2d5e9bdebe5c99ccbc793dd37ca6872ba433848a/research/moore57-balanced-half-fibers-at-least-thirty-mixed.md) (also an [independent local proof](./heraclitus_moore57_balanced_two_block_at_least_30_broken_matchings_20261216.md)) excludes it. The new result below rules out the remaining, all-57-affected profile in **any positive mark dimension**, without requiring full-rank leakage.

## A two-endpoint zero space in the leakage matrix

Let W_i be the chosen equal-dimensional real mark spaces in the slot contrasts (for partitions these are the centered block-constant spaces). Write U_ji for a branch matching on the whole slot contrast, A_ji for its compression between marks, and K_ji for its perpendicular leakage. The Moore equation on slot contrasts gives, with A symmetric and L=KᵀK,
`A²+A+L=56I,   AL=LA.`
Clean seams have orthogonal A_ji, and broken seams have nonzero leakage. On an oriented seam reciprocity of the full orthogonal matching gives
`K_jiᵀK_ji=I−A_jiᵀA_ji,   K_ijᵀK_ij=I−A_ji A_jiᵀ.`
In particular their traces agree.

Suppose the broken graph is a two-edge path u–w–v plus isolated pairs. The only off-diagonal block in L, up to transpose, is uv. Put R=L_{ {u,v},{u,v} } and S=L_ww. Both are PSD and tr R=tr S>0 by the reciprocal trace identities. For any branch i on an isolated pair, the seam iw is clean. The iw block of AL=LA says A_iw S=L_ii A_iw; hence L_ii is orthogonally conjugate to S. The seams iu and iv are also clean, so with B_i=[A_iu,A_iv] we get
`B_i R=L_ii B_i,   B_i B_iᵀ=2I.`
The image of B_iᵀ is invariant under R and the restriction is orthogonally conjugate to L_ii. Its trace exhausts tr R; positive semidefiniteness forces zero on the complementary orthogonal subspace. Thus for **every** such i,
`R=(1/2)B_iᵀ L_ii B_i.`

Write X=im R_uu, Y=im R_vv and r=rank S>0. Each of X,Y has dimension r, and R has rank r with range contained in X⊕Y. The subspace Z=(X⊕Y)∩ker R thus has dimension r. View Z as supported only at the endpoints. Every isolated-pair branch i sees A_{i,{u,v}} Z=0: by the factorization of R, the image lies in ker L_ii, but by the diagonal formulas A_iu X and A_iv Y are contained in im L_ii. These subspaces meet trivially.

The middle branch similarly sees zero. For either endpoint u, R_uu=I−A_wuᵀ A_wu by its unique broken seam. Therefore A_wu X is contained in im(I−A_wu A_wuᵀ)⊆im S, the last inclusion because that positive-semidefinite term is one summand of S. Similarly A_wv Y⊆im S. On the other hand AL=LA puts A_{w,{u,v}}Z in ker S. Hence it vanishes.

Finally the endpoint block A_{ {u,v},{u,v} } preserves both ker R and X⊕Y. The first assertion is its commutation with R; the second follows in diagonal-block notation from A_uv R_vv=R_uu A_uv. It has zero diagonal and an orthogonal off-diagonal block because uv is clean. It squares to I. We have shown Z is A-invariant, lies in ker L, and A²=I on Z. On a nonzero invariant subspace of ker L, however, A²+A=56I, impossible for an operator with eigenvalues ±1. This rules out the path-plus-pairs profile without needing any rank assumption on S.

This sharpens only the previous sparse partition model. It does not exclude a graph with 30 or more broken seams, or settle the Moore existence problem. For arbitrary non-partition mark spaces it excludes the path-plus-pairs equality profile, but does not here rule out the cycle equality profile. The tradeoff is distinct from counting individual misplaced leaf edges.
