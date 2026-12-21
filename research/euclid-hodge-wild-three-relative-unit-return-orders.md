# Wild ternary relative units distinguish cyclic from noncyclic gluing

The [wild conductor calculation](https://github.com/eliottcassidy2000/math/blob/91c949b36b8d16c55e4c71a484c94e65012f229c/research/hadamard-hodge-wild-three-crossed-order-conductor.md) and the [dyadic relative-unit test](https://github.com/eliottcassidy2000/math/blob/d1d2e3ee4bc4dd33e4d79f1d528c7ccbfe3d42bb/research/cauchy-hodge-crossed-dyadic-unit-quotient-return-orders.md) have a common refinement. For a totally ramified cubic local field at 3, let d be the discriminant exponent. The normalized crossed order has relative unit group C₂² times:

| Case | 3-primary relative unit group |
|---|---|
| d=3 | C₉ × C₃ |
| d=4, cyclic | C₃³ |
| d=4, noncyclic | C₉ × C₃ |
| d=5 | C₂₇ × C₃ |

The two d=4 cases have identical additive quotients and identical conductor exponents. Here “cyclic” refers to the local cubic field over Q₃, not the additive quotient or geometric cycles.

## Reduce the quotient to the cubic principal units

After omitting the maximal singleton, the source order consists of triples (u,u+3v,u+w) with w in J=3K+3^s Z₃, K=ker τ, τ=Tr/3 and s=2 for d=3,4 and s=3 for d=5. The residue signs give C₂². After dividing through by the first coordinate the second principal-unit group is already in the crossed units; the third gives P=(1+πO)/(1+J). The deep subgroup (1+3O)/(1+J) is C_(3^(s−1)): the ordinary 3-adic logarithm identifies it with 3O/J and its coordinate is τ(log)/3 modulo 3^(s−1). To check log(1+J)=J, note that J is closed under multiplication; if z∈J then z/3∈K+3^(s−1)Z₃. For s=2 all terms of log beyond linear are in 9O and hence J. For s=3 we have τ(K·K)⊂3Z₃, by the [wild discriminant law](https://github.com/eliottcassidy2000/math/blob/4b5cd7102a5accc9061fe72d9d2fac31db3c3053/research/euclid-hodge-mumford-crossed-order-discriminant-law.md). This also gives τ(K³)⊂3Z₃ by splitting the product of two factors into scalar plus trace-zero parts. Thus the quadratic and cubic logarithm terms, with their denominators, have trace scalar divisible by 27; higher terms already lie in 27O. Surjectivity on J follows by the logarithm's congruence-preserving bijection on 3O/3^N O and equal counts for image and domain J/3^N O, N≥s.

The residual quotient (1+πO)/(1+3O) is C₃²: order 9, killed by cubing, with generators 1+π and 1+π² distinguished by their first nonzero uniformizer depths. Therefore P has order 3^(s+1). Under the deep logarithm, cubing an arbitrary y∈1+πO gives scalar τ(log(y³)) = log(Norm(y)), by applying the norm to y³ and dividing the trace by 3. It remains to read Norm(y) modulo 3^s. On deep units y∈1+3O its logarithm spans 9Z₃ by the trace and log bijection.

## Compute the two shallow norms

Use an Eisenstein equation π³+uπ²+vπ+w=0. Direct expansion gives
```
Norm(1+π)  = 1−u+v−w,
Norm(1+π²) = 1+u²−2v+v²−2uw+w².
```
At d=3, v has valuation one, so the second norm detects one nonzero digit mod 9. At d=4, v is divisible by 9 and u,w have valuation one; the second norm is 1 mod 9, and the first is 1 mod 9 iff u+w=0 mod 9. The discriminant unit after division by 3⁴ reduces to −(u/3)(w/3) mod 3. This is a square iff u+w=0 mod 9, which is exactly the cyclic cubic case by the cubic discriminant criterion. For example π³+3π²−3 is cyclic, and π³+3π²+3 is noncyclic. At d=5, u,v are divisible by 9, while w has valuation one, so the first norm generates the full order-nine deep register. Accordingly the cube image has order 3, 1 or 3, and 9 respectively. Together with the group orders and the fact that the deep register is cyclic, this proves the table.

This concerns the normalized spectral coefficient order, not the actual integral cycle image.