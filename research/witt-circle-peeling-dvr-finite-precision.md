# Circle peeling survives imperfect lifts up to an exact precision budget

The [field-level circle peeling identity](https://github.com/eliottcassidy2000/math/blob/900e422da074da9d890687d35277c89691a20a0f/research/witt-two-block-circle-peeling-exact-named-rank.md) has an integral version with a controlled error. Work over a DVR R with uniformizer π. After integral projective changes of coordinates, let the marked circle equation be L=Y₁X₀−X₁Y₀. Choose a+b+1 named evaluations T with distinct diagonal reductions and suppose L vanishes modulo π^k at each (k≥1). Let S be an arbitrary further bank whose residues are off the circle, so L is a unit at each of its sites.

For bidegrees a,b≥1, the evaluation bank of degree (a,b) on T∪S, reduced modulo π^k, is equivalent by invertible row and column operations to
```
I_(a+b+1) ⊕ [evaluation in degree (a−1,b−1) on S].
```
In particular its integral Smith profile agrees with this block description after truncating every exponent at k (including infinite exponents for missing rank). Extra named sites whose lifts satisfy L≡0 mod π^k and whose reductions lie on the circle may also be included: they supply zero additional rows after peeling modulo π^k.

## Proof: peel in the quotient, lift the coordinates

Restriction to the diagonal on the free module of bidegree-(a,b) forms is surjective onto degree a+b binary forms. Every monomial on the diagonal factors at the two degree caps, so choose an integral section U by picking one such factorization per monomial. The kernel is L times the degree-(a−1,b−1) module: vanishing on the diagonal is divisibility by its equation, or follows by replacing adjacent monomial representatives using L. Thus this choice yields an actual integral change of basis before evaluation.

The T evaluations on U form a square matrix with unit determinant, since mod π it is projective interpolation at distinct points. Use it as the first pivot block. Modulo π^k the complementary columns Lg already vanish on T; thus the lower-right block after elimination is exactly L(P)g(P) on each P∈S, congruence only being used on the named pivot bank. Rescale those rows by units L(P). The same eliminated rows at the extra near-circle sites are zero modulo π^k. This proves the block decomposition over R/π^k. Equivalently one can perform all elimination over R and say that the true residual matrix differs from this block by an entrywise π^k correction. Integral Smith form over a quotient records precisely the truncated exponent list.

## Sharpness already in bidegree (1,1)

Take the mark L=y−x on the affine chart, with T={(0,0),(1,1),(2,2)} over Z₅. Take a fourth near-circle site (3,3+5^k), so the four distinct diagonal residues are 0,1,2,3. The first three readings are unit pivots and the residual basis vector is L. The fourth row contributes a Smith exponent of exactly k, not infinity. Replacing that site by (3,3) instead erases the residual row integrally. The two lift banks are identical mod 5^k, yet differ in actual rank. Thus one cannot infer any extra digit of the residual profile without a stronger mark.

One can iterate with several circles in sequence, keeping track only of the smallest precision certified along the sequence: each stage is an equivalence over that common quotient, not an assumption that higher-order corrections vanish. This gives a comparison across integral precision layers at one prime, not cross-prime gluing.
