# The balanced angular determinant in every rank

For B=(C_(p^b))^r, p odd, let X_j be the generator-averaged angular block at weight ω^j, 1<=j<=p−2. Put n=rb, m=p−1, and N=(p^r−1)/(p−1) times the sum of p^((r−1)i) for 0<=i<b (the number of nonidentity cyclic marks). Then
```text
v_p det X_j = N(n/2 − j/m) + n(j/m − 1/2).
```
This extends the determinant stage of the [rank-two Smith proof](https://github.com/eliottcassidy2000/math/blob/fb6b73aca8ccde90db520967ebb8dadeda50574b/research/scalar-angular-two-long-rank-two-smith-conjecture.md) to arbitrary balanced rank. In higher rank the determinant does not by itself determine the middle Smith factors. The proof uses rational wave spaces only, not an integral wave splitting.

## Which wave sees each block?

Use the symmetric dot product and compatible projective generators (first unit coordinate normalized to 1). Marks of order p^d are the projective points P_d over Z/p^d; the reduction from depth d to d−1 has fibers of size p^(r−1). Over Q_p write W_1=Q_p^(P_1) and, for t>=2, let W_t be the functions on P_t with sum zero on each parent fiber. Put d_t=dim W_t. Averaging gives the decomposition into pullbacks of W_t, t<=d, at each level d.

The block from column depth e to row depth d is zero if t=d+e−b<=0. Otherwise it is p^(d−1) times the pullback/pushforward of the matrix
```text
F_{t,j}(u,v) = ω^j( (u·v)/p^(t−1) mod p )
```
if p^(t−1) divides the dot product, and zero otherwise, with value zero also at argument zero. It acts only on the t-wave: summing over refinement fibers kills higher waves, and summing on a single parent fiber kills the lower waves. For the latter assertion when t>=2, an orthogonal parent pair gives a **nonzero** linear functional on each child fiber. In a chart with pivot coordinate 1 the tangent consists of changes with zero pivot coordinate, and if the functional were zero the orthogonality condition would force the other parent vector itself to vanish mod p. Thus the block's row and column sums on each parent fiber are zero by nontriviality of the weight.

It follows that for each t the b−t+1 copies of W_t are paired anti-diagonally by d+e=b+t. The scalar on a block is p^(d−1+(r−1)(e−t)), since p^((r−1)(e−t)) is the number of last-level column refinements. The sum of these scalar exponents over the copies, per basis element, is
```text
(b−t+1) [ (rb−(r−2)t)/2 − 1 ].
```
For rank one the higher W_t are zero and the known cyclic diagonal already gives the formula. Henceforth take r>=2.

## Tangent Fourier transform removes the weight from the residual matrix

For t>=2 fix two orthogonal parent marks u,v mod p^(t−1). With chosen lifts and tangent coordinates x,y in the two copies of F_p^(r−1), the child block has kernel
```text
ω^j(c + v0·x + u0·y),
```
where u0,v0 are the reduced primitive vectors and c comes from the two parent lifts. Over Q_p(ζ_p) transform each fiber, omitting the constant mode. A mode ξ on the column fiber can contribute only if ξ=k u0 restricted to the tangent at v with k!=0. It then contributes to the row mode with frequency −k v0, with coefficient
```text
p^(r−2) G_j · ω^j(k)^(-1) · ζ_p^(−kc),
G_j = sum_z ω^j(z) ζ_p^z.
```
Here k depends on the column (v,ξ), **not** on the allowed row parent. Indeed the restriction from the hyperplane v0^⊥ to the tangent dual at v is an isomorphism (the pivot at v is a unit); ξ therefore identifies a unique projective reduced direction u0 and then the unique scalar k in the normalized chart. Consequently after scalar G_j and unit column factors are removed, the remaining W_t matrix is independent of j. In particular the difference of its determinant valuations at j and m−j is d_t(1−2j/m), using v_p(G_j)=(m−j)/m. The last identity also follows directly by expanding ζ_p^z in powers of ζ_p−1 and using the first nonzero power sum at degree m−j.

The **sum** of the two determinant valuations is fixed by [angular reciprocity](https://github.com/eliottcassidy2000/math/blob/877ea21d7eda40e68b046ec22bf1e75362fef343/research/scalar-angular-incidence-reciprocal-smith-duality.md). Compose the two anti-diagonal blocks on the t-wave: the two scalar exponents sum to rb−(r−2)t−2, whereas the full reciprocal composition is p^(rb−1) times identity. Thus
```text
F_{t,j} F_{t,m−j} = p^((r−2)t+1) I   on W_t,
v_p det(F_{t,j}|W_t) = d_t [ (r−2)t/2 + 1 − j/m ].
```
Combining with the scalar exponent above removes t: every higher wave contributes (b−t+1)d_t(rb/2−j/m).

## Base wave and final sum

At t=1 use the [elementary monomial Smith rule](https://github.com/eliottcassidy2000/math/blob/028c7767c79ef213d2483cfdbf076c2c4109b686/research/scalar-angular-smith-one-long-cyclic-summand.md): a truncated monomial with all exponents between 0 and p−1, total degree D congruent to j mod m, gives exponent (D−j)/m. There are d_1=(p^r−1)/m of these. To sum D, fix one coordinate: the other r−1 coordinates distribute their total-degree residues with multiplicities (p^(r−1)−1)/m, plus one extra at 0. This follows by convolving the residue counts of one coordinate, which are one everywhere plus an extra at 0. Therefore the selected sum of the fixed coordinate is (d_1−1)m/2+j. Summing across coordinates gives
```text
v_p det F_{1,j} = d_1(r/2−j/m)+r(j/m−1/2).
```
The scalar on the first-wave copies adds b d_1 r(b−1)/2. Finally sum all waves and use sum_t (b−t+1)d_t=N. This gives the displayed formula.

For instance p=5,r=3,b=2 has N=806; the determinant valuations at weights 1 and 3 are 2215 and 1815. Their sum is 5·806 as required by reciprocity. Direct elimination at p=3,r=3,b=2 gives (3,20,42,42,20,3), of weighted sum 325, agreeing with the formula. No claim is made here for unbalanced groups beyond the [separate fixed short-block increment](https://github.com/eliottcassidy2000/math/blob/a2a5438a9e71796d934007373c39522c1bfb5889/research/scalar_angular_long_tail_determinant_and_boundary_plateau_20261215.md).

The [concurrent all-rank Fourier calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/36e8e14a8321759ce0703cb595338ab94b06993a/notes/scalar-angular-balanced-all-rank-fourier-determinant.md) independently identifies the same fiber frequency mechanism and determinant.
