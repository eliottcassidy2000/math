# Exact higher tensor rank of the next Witt carry

The [two-factor obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/585e57c6be2006213c30032574eabcb60a2293ea/sources/heraclitus-witt-higher-precision-exact-tensor-carry.md) separates a composition-algebra section from the rule for acting on products. Keep its actual coefficient operator, which is defined by the [pinned addition substitution](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M36453.lean#L69-L78), and ask for the cost of a single next-digit read on d factors rather than two.

Fix a coordinate v, m=p^r, d>=2, and a normalized lift f=D_(m e_v)+g with g from old precision. Project each of the d coproduct legs to **positive pure-v exponents**. If d<=m, put n=m−d+1. Over the infinite coefficient field used in the [operator realization](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M62172.lean#L56-L104), this projected carry has
```
ordinary tensor rank = (d−1)(n−1)+1,
border rank          = n.
```
Here ordinary rank counts products of d linear reads in an exact separated formula. Border rank allows an algebraic limit of such formulas. At d=2 both equal m−1, the earlier binary-leg rank. At d=3 the ordinary rank is 2m−5 and the border rank is m−2. The answer is independent of the old correction g; projection discards other coordinate contributions. With g=0 this is also the whole d-leg part with every leg nonconstant. If d>m the projected part vanishes. This is a finite operator theorem, not a common lattice or cross-prime transport for the certificate.

## Identification as a local multiplication tensor

For positive exponents i_1,...,i_d in the v-coordinate, the entry is f(y_v^(i_1+...+i_d)), since the operator coproduct is dual to ordinary multiplication of probe monomials. All entries with sum above m vanish, so each i_j is at most m−d+1 on the support. Set i_j=1+j_j. The surviving tensor is
```
T(z_1,...,z_d) = ℓ(z_1 ... z_d),   R=K[t]/(t^n),
ℓ(t^j)=f(y_v^(d+j)),        ℓ(t^(n−1))=1.
```
The perfect top-coefficient pairing identifies ℓ with the functional “take the coefficient of t^(n−1) after multiplying by u”, where u has constant term 1. Explicitly u_j=ℓ(t^(n−1−j)). As multiplication by u is invertible on one leg, both ranks are the same as for the top-coefficient tensor with g=0. This is why correcting an old digit cannot reduce the fully positive carry.

## Exact rank: eliminate a radical basis, then contract at a unit

For n=1 the formula is immediate. For n>=2, start at d=2: the top-coefficient matrix is anti-diagonal, of rank n. For d>=3 consider any rank-R decomposition. Its first-leg linear forms restrict to a spanning family in the dual of the ideal (t): otherwise a nonzero element of (t) annihilated by all of them would annihilate the tensor, contrary to the perfect top pairing after fixing the other d−2 legs at 1. Pick n−1 forms whose restrictions are a basis there. Their common kernel in R is a line not contained in (t); choose a nonzero u on that line. It is a unit. Contracting the first leg at u removes at least n−1 summands, but the remaining tensor is equivalent to the (d−1)-leg top-coefficient tensor, by absorbing the unit in another leg. Thus rank_d>=n−1+rank_(d−1), giving the lower bound. This is the same local-algebra rank principle as the [Alder–Strassen setting](https://doi.org/10.1016/0304-3975(81)90070-0) for bilinear multiplication, applied one factor at a time.

For the upper bound take (d−1)(n−1)+1 different points. The product of the first d−1 representative polynomials has degree at most (d−1)(n−1). Interpolate it from evaluations there, multiply by the last polynomial, and take the top coefficient. Each evaluation site supplies exactly one product of d linear forms.

## Border rank: split the thickened point

Replace t^n by the monic polynomial ∏_(j=1)^n(t−ε^j), where ε is a parameter. These n roots are distinct over the function field K(ε) even when K is finite. On the fixed n-dimensional vector space of representatives, multiply and reduce modulo this polynomial, then read the coefficient of t^(n−1). The resulting tensor depends polynomially on ε by monic division and specializes at zero to the desired tensor. Over K(ε) the quotient is a product of n copies of the field, so this tensor has rank at most n by evaluating at those n roots. The original tensor has a rank-n one-leg flattening (fix all but two legs at 1 to see the anti-diagonal), proving the matching border lower bound. This is the explicit one-coordinate smoothing behind the general [higher structure tensor viewpoint](https://arxiv.org/abs/2604.19872).

The distinction for a transport scheme is exact: a split spectral approximation can carry the d-input read with only n channels, whereas an exact separated formula for the same collapsed finite chart needs (d−1)(n−1)+1. The gap concerns the pure next-digit product rule, not the rank of any unextracted Lean evaluation matrix.


## Mixed directions and field size

The ordinary pure-coordinate rank was [independently obtained for all numbers of factors](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e79d6dab7050a5def62f973075de3328adb15d14/sources/witt-higher-precision-multifactor-carry-exact-tensor-rank.md). The border calculation above shows that generic splitting over a one-parameter rational extension uses n terms and works over any base field, not just one large enough for ordinary interpolation.

For a nonzero mixed read with pure coefficients c_i, the lower bounds on both ranks still hold by restricting all d legs to one coordinate with c_i≠0. Suppose c_i=c_* λ_i^m for some c_*≠0, automatic in a perfect field. The [one-line construction for two factors](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1a2254866ebdd92d505cf3968cf2bb2fbd1b241e/sources/hardy-witt-mixed-direction-carry-perfect-imperfect-ranks.md) actually transfers both higher ranks: use the degree-m functional under y_i↦λ_i t. All mixed monomials of degree m in its difference from the prescribed pure read are old, and the pullback sends each positive leg to a positive one. It is therefore a pullback of precisely the one-variable carry computed here. This gives the minimum exact rank (d−1)(n−1)+1 when the field is infinite and the minimum border rank n without a field-size restriction, under the stated common power-class condition. For arbitrary imperfect coefficients the lower bound still applies; this does not classify the higher-rank field obstruction.
