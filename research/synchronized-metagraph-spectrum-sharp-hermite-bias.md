# A sharp Hermite spectral bias for synchronized chart flips

Fix L≥2 tournament layers and Q≥1 colors (colors are held fixed during flips; take the disjoint union over color profiles). Put B=binom(m,2), N=LB and K=L(m−2). For the weighted quotient adjacency of the cube on the N orientation bits, let μ be its empirical eigenvalue distribution in the index j=(N−λ)/2. Then, with Z standard normal and He_L the probabilists' Hermite polynomial,
```
TV(μ, Bin(N,1/2)) ~ [B/(2Q)] · 2^(−K) N^(−L/2) E|He_L(Z)|.
```
This is a different scale from the first simple adjacency defect. For L≥3 the same sharp TV formula holds for simple adjacency after the same index rescaling. For L=2 we do not transfer the leading TV constant to simple adjacency.

## From the signed index to a Gaussian derivative

The [shared signed Walsh index](https://github.com/eliottcassidy2000/math/commit/4811b57cdad7f559aa201bda57b74facd0f2cb2d) gives the coefficient law by orbit trace. The identity gives the binomial. A named vertex transposition has L negative fixed coordinates and K positive orbits of length two. Relative to the identity color count its color weight is 1/Q. Its polynomial is
```
(1−z)^L(1+z)^R(1+z²)^K,   R=N−L−2K.
```
The absolute coefficient sum of every other nonidentity permutation is at most 2 to the number of orientation-coordinate orbits. A bounded permutation of defect ≥2 loses at least 2L(m−q) bits on contacts from its q moved labels to fixed labels; for large q the moved-pair orbit bound gives a geometric tail. Thus the normalized total of the remaining absolute sums is O(poly(m)2^(−2K)). The normalization of the identity by the total Burnside count also differs from one by this smaller amount.

After division by 2^N the transposition polynomial is 2^(−L−K) times Δ^L applied to the law of X+Y for independent X~Bin(R,1/2), Y~2Bin(K,1/2), where Δ is the first unit difference. Replacing Y by its mean K changes the L1 norm by at most E|Y−K|·||Δ^(L+1)Law(X)||_1, by telescoping unit translations. Since K=O(m), R~N~m², this is relatively O(m^−1/2) once the following binomial asymptotic is used.

For b_R=Law(X), the exact coefficient identity is
```
(Δ^L b_R)(j) = 2^L b_(R+L)(j) K_L(j;R+L)/binom(R+L,L),
```
where Σ_l K_l(j;n)t^l=(1−t)^j(1+t)^(n−j). For fixed L, put t=u/√n and Z_n=(2j−n)/√n. The normalized coefficient n^(−L/2)K_L tends, coefficientwise as a polynomial in Z_n, to (−1)^L He_L(Z_n)/L!. The binomial CLT and bounded fixed moments (from its elementary subgaussian moment generating function) give
```
||Δ^L b_R||_1 ~ (2/√R)^L E|He_L(Z)|.
```
The factors 2^L cancel against the transposition orbit normalization. Multiplying by B named transpositions and taking half the absolute coefficient sum proves the formula.

## First rank defect and transfer to simple adjacency

Let W be the weighted quotient and S its symmetric conjugate, with S_cd=√(W_cd W_dc). Let A be simple adjacency in the same chart coordinates. For L=2 the leading exceptional classes have precisely one common twin pair. Flipping that pair's arc in either layer reaches the same new rigid class, whose pair remains a common twin. Isolated cases form matched class pairs; in S−A each contributes a 2-by-2 off-diagonal block with entries 1. Other near witnesses or simultaneous twin pairs have rank at least two and exponentially smaller probability by the standard bounded-witness contact bound. Keeping or removing their neighboring exceptional cases changes the count by at most a polynomial factor times that smaller probability. It follows that
```
rank(S−A)/#classes ~ B·2^(−K)/Q,             L=2.
```
For L≥3 the dominant exceptional rows are instead the single-anomaly triples of the [second degree coefficient](https://github.com/eliottcassidy2000/math/commit/4811b57cdad7f559aa201bda57b74facd0f2cb2d): every layer is cyclic on that triple, all outside columns uniform except one mixed column in one layer. The chart is rigid. Flipping either majority contact reaches the same partner class with the complementary mixed-column type, again rigid, and the same witness gives the reverse pair of flips. Away from further near witnesses these pair off into matching 2-by-2 blocks as above. Their class proportion is
```
α = 3L(m−3) binom(m,3)·2^(−2K)/Q² ·(1+o(1)).
```
A common cyclic-triple stabilizer or an internal transitive/cyclic anomaly has only O(binomial(m,3) 2^(−2K)) mass, smaller by one power of m. Other joined ranks have exponentially smaller mass by the [shared exact layer bound](https://github.com/eliottcassidy2000/math/commit/42039a1be44495e7a5aceffed0a5e64f2effbd2c). Remove these exceptional rows and columns, losing at most twice their number in rank; for combined-rank exceptions one may also discard nearest neighbors, a polynomial overhead at the smaller exponential scale. A mixed-column chart has just its single duplicate to another rigid mixed-column chart, apart from entries incident to the already removed nonrigid rows. The remaining perturbation is the stated matching plus zero rows. Thus rank(S−A)/#classes ~ α for L≥3.

If two real symmetric matrices differ by rank r, each exact eigenvalue multiplicity changes by at most r, by intersecting its eigenspace with the perturbation kernel. Since S has only the N+1 cube-grid eigenvalues, the total variation between the empirical laws of S and A is at most (N+1)r/#classes, including off-grid mass. For L≥3 this is exponentially smaller than the leading Hermite bias, proving the simple adjacency extension. For two layers the first rank-defect scale is larger than the weighted bias, so the same argument cannot decide simple adjacency's leading constant. Neither statement is about an extremal spectral gap.
