# The p-colour tournament evaluation law: exact odd-characteristic Witt cutoffs

Extend [Euler's binary one-cross Witt rank](./euler-binary-idempotent-one-cross-witt-rank.md) and [the rank-one idempotent dictionary](./paley-octad-rank-one-idempotent-matrix-gluing-all-dimensions.md). The natural p-option superclass has a p-valued arc a in one direction and 1−a in the reverse direction, with unit diagonal. It is not the same as a binary tournament embedded in an odd field.

For an odd prime p, let m marked vector–covector frames (v_i,α_i) in F_p^n satisfy α_i(v_i)=1 and α_i(v_j)+α_j(v_i)=1 for i≠j. Their evaluation matrix M has M+Mᵀ=I+J. Conversely every such matrix of rank at most n factors into such frames.

## Exact rank and width

Write χ for the quadratic character of F_p. The minimum rank of M is m−w(q), where w(q) is the maximal totally isotropic dimension of the symmetric form I+J; because 2 is invertible, attainability has precisely the same kernel construction as in the binary case. Explicitly:

- If p∤m+1 and m is odd, the rank is (m+1)/2.
- If p∤m+1 and m=2k, the rank is k when χ((-1)^k(m+1))=1, and k+1 otherwise.
- If p|m+1 and m=2k, the rank is k.
- If p|m+1 and m=2k+1, the rank is k when χ((-1)^(k+1))=1, and k+1 otherwise.

Consequently the largest marked width in dimension n is exactly
[
 \boxed{\begin{cases}
 2n+1 & p\mid n+1\text{ and }\chi((-1)^{n+1})=1,\\
 2n & \text{otherwise, if }\chi((-1)^n(2n+1))\ge0,\\
 2n-1 & \text{otherwise}.
 \end{cases}}
]

Unlike the binary mod-eight Gauss-sum law, the two nearby integers 2n+1 and n+1 are now literal discriminant and radical tests. They explain the arithmetic raggedness of the dimension cutoffs, not merely a general linear-rank inequality.

## Proof of the rank law

For any allowed M its quadratic form is xᵀMx=xᵀ(I+J)x/2. Its kernel is totally isotropic. Conversely take a maximum totally isotropic subspace K, choose a basis starting with K, and define a bilinear form with all columns of K zero, diagonal equal to the prescribed quadratic form, and off-diagonal pair sums equal to its polar form. Inside K all required entries vanish; on cross pairs place the polar value in the column outside K. Transform back to the original basis. The resulting M realizes the prescribed quadratic form and its symmetric part equals I+J, so its diagonal is one and every cross pair sums to one. Its kernel contains K and the opposite inequality forces equality.

The determinant of I+J is m+1. If this vanishes mod p, the radical is the one-dimensional span of the all-ones vector. The restriction to the first m−1 coordinate directions has determinant m≡−1 and is a nondegenerate complement to the radical. Over F_p a nondegenerate form of dimension 2k has Witt index k iff its determinant times (-1)^k is a square, and otherwise k−1; odd dimension 2k+1 has Witt index k. One elementary justification: diagonalize, split isotropic hyperbolic planes successively, and use the pigeonhole intersection of the two sets of scaled squares to produce a nonzero isotropic vector in dimension at least three. The residual anisotropic part has dimension at most two, and a two-dimensional form splits precisely when its negative determinant is square. Adding the radical in the singular case yields all four rank clauses.

Since rank(I+J)≥m−1 and is at most twice rank(M), m≤2n+1. The four clauses decide in turn whether m=2n+1,2n,2n−1 is possible; the last always is. This proves the sharp width formula.

## The important extra scale bit

For p=2, a factorization automatically has unequal points and hyperplanes. Over odd p the assertion needs a mark: if v_j=λv_i then α_i(v_j)=λ and α_j(v_i)=λ⁻¹. Hence a projective collision is possible **exactly only if λ²−λ+1=0**. The same criterion holds for proportional covectors. If p≡5 mod6 there are no roots, so all endpoints are pairwise projectively distinct and the same exact width applies to nonincident projective flags with a chosen lift. At p=3 the root is −1, and for p≡1 mod6 the two roots have order six. The marked theorem remains valid, but forgetting the lifts can identify frames. No projective-width assertion is made in those cases without an additional no-proportionality condition.

No projective point can contain more than two marked columns: normalize one to scale 1; any others must be roots of the equation, and the ratio of the distinct order-six roots is order three, not another root. The same argument works for rows and for p=3 (one root). Thus the ambiguity is a tiny scale seam, not an arbitrary multiplicity.

## First widths (dimensions 1 to 12)

p=3: 2, 3, 5, 8, 11, 12, 14, 15, 17, 20, 23, 24

p=5: 1, 4, 5, 9, 10, 11, 14, 15, 19, 20, 21, 24

p=7: 2, 3, 6, 8, 9, 11, 13, 15, 18, 20, 21, 24

p=11: 1, 4, 6, 8, 10, 11, 13, 15, 18, 19, 21, 24

p=13: 2, 3, 5, 8, 9, 12, 13, 16, 17, 19, 22, 25

p=17: 1, 3, 5, 8, 9, 12, 14, 16, 18, 20, 21, 24

An exhaustive independent matrix check at sizes m≤5 for p=3 and m≤4 for p=5,7 corroborates every minimum rank; counts of minimizing matrices:
```
[[3,1,1,1],[3,2,1,1],[3,3,2,12],[3,4,3,270],[3,5,3,270],[5,1,1,1],[5,2,2,5],[5,3,2,30],[5,4,2,30],[7,1,1,1],[7,2,1,2],[7,3,2,56],[7,4,3,17150]]
```

The general p-colour tournament no longer treats the arc as only a Boolean choice: reverse is the affine involution a↦1−a. Its idempotent comparisons require the marked scale, particularly when the sixth-root equation opens a projective alias. This is a direct arithmetic gluing analogue of the golden-quintic lattice's distinction between a matrix and a split scalar realization. It also separates the mod-8 binary Witt phenomenon from the odd-prime determinant/radical phenomena, and supplies a genuine p-colour extension of the octad theory rather than a claimed solution to Chan–Pak or Fermat primes.
