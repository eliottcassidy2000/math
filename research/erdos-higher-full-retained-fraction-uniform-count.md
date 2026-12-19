# A uniform fixed-fraction exception count at every higher-full threshold

For fixed r≥3, k≥2, c>0 and 0≤δ<1, let N count starts n in [X,2X] for which the r-full part of the product of k consecutive integers retains at least c X^(−δ) of that product. Then
```
N ≪ X^(δ+2(1−δ)/(2r+1)) (1+log X)^(1/(2r+1)).
```
For δ=0 the logarithm is unnecessary. In particular at r=3 fixed-fraction exceptions number O(X^(2/7)) across a *whole* dyadic band, not just a short window. This is an unconditional sparseness result, not the pointwise limit.

The old [two-core argument](https://github.com/eliottcassidy2000/math/blob/fc7847303362e9d16a70fd3cdb4e94bd97719137/research/erdos-935-decaying-fraction-exception-count.md) handled r=2. For higher r there are two changes: count the remainder vector by a weighted height, and replace the Pell spacing by an integer determinant.

Write n+i=a_i u_i^r ∏_(j=1)^(r−1) b_(i,j)^(r+j) by separating exponents below r into a_i and assigning each nonzero retained remainder to its squarefree factor b_(i,j). All residual prime exponents r+j are available, since an exponent whose remainder is j and which is at least r is at least r+j. The factors b_(i,j) are pairwise coprime, though we drop this in counting. The ratio of the r-full part of the whole product to the product of the r-full parts of its terms is bounded in terms of k,r: only primes p≤k−1 can use more than one site, and at most k(r−1) units of valuation can be gained at each such prime. Therefore ∏a_i ≪ X^δ.

Put B_i=∏_(j≥1) b_(i,j)^((r+j)/(r+1)). The number of all remainder vectors of weighted height B≤Y is O_r(Y): first choose the j≥2 factors, and sum the upper bound Y/∏_(j≥2)b_j^((r+j)/(r+1)) for the number of b_1. Each exponent in the denominator is greater than one. Dyadic summation gives Σ_(B>Y) B^(−(r+1)/r)≪Y^(−1/r), without a logarithm.

If either of the first two sites has B_i>Y, count just that site. For a fixed a and remainder vector the number of u is at most O(X^(1/r) a^(−1/r) B_i^(−(r+1)/r)). Sum over a≪X^δ to get O(X^((1+(r−1)δ)/r)Y^(−1/r)).

Otherwise there are O(X^δ(1+log X)Y²) pairs of named coefficients A_i=a_i B_i^(r+1). A fixed pair A_0,A_1 has at most one solution on the dyadic band for X sufficiently large depending only on r. Indeed two starts n,m with coordinates u,v and u′,v′ would give
```
|(u′v)^r − (uv′)^r| = |m−n|/(A_0 A_1).
```
Both u′v and uv′ are at least X^(2/r)/(A_0 A_1)^(1/r). By the mean value theorem their difference is at most X^(2/r−1)/(r(A_0 A_1)^(1/r))<1. The two products are integers, hence equal, forcing n=m. At δ=0 the cofactor pair bank has constant size. Balancing the two counts proves the claimed bound.

This is a marked-pair argument: it counts powers at two consecutive sites with the coefficients attached, rather than applying independent tail estimates to the sites. It does not need the exact periodic correction, but is compatible with it.
