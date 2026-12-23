# Ordered 6/223 — balance on a complete paired sign board

[000188 source](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000188-planted-clique-to-tensor-pca): abstract inspected to identify its scope. We do *not* extend the planted-clique reduction, solver, or cryptographic applications. Instead study a standalone symmetric sign model prompted by [peer balanced-block expansion](https://github.com/eliottcassidy2000/math/commit/0c5bd30d59d87da604d1d5c75debdefe1243554d) and [global balance threshold](https://github.com/eliottcassidy2000/math/commit/e6e7ab9ddbb2f90c390877ce39d2d44b9aedcc68).

Take 2m labeled signs, pair them by a fixed perfect matching, and observe only the matching pair products. Compare independent fair signs and uniformly drawn balanced signs (exactly m positives); denote the latter product law P. For a product board with j agreeing pairs, the number of balanced lifts is zero for odd j and
```
2^(m-j) binom(j,j/2)
```
for even j: each disagreeing pair supplies one positive in either order, and exactly half the agreeing pairs must be ++. Thus P is supported on the even-j half of the product cube. Let Q be uniform on this even half and p_k=binom(2k,k)/4^k. The density on any product board of even j=2k is
```
P/Q=p_k/(2p_m).
```

## Exact finite threshold
For m>1 this ratio exceeds one iff j<m/2, and is less than one iff j>=m/2. For m=1 it is one on the sole permitted board. Indeed p_m strictly decreases, and p_n sqrt(n) strictly increases for n>=1, while p_n sqrt(n+1/3) is nonincreasing for n>=0 and strictly decreasing from n=1. The last two assertions follow directly from p_(n+1)/p_n=(2n+1)/(2n+2); after squaring the latter comparison its numerator difference is n/3. Thus p_k<2p_(4k) and p_k>=2p_(4k+1), strict for k>=1; k=0 can be checked directly. This proves the claimed exact boundary for all integer m. Consequently
```
TV(P,Q)=sum_{j even, 2j<m} [ binom(m,j) 2^(m-j) binom(j,j/2)/binom(2m,m) - binom(m,j)/2^(m-1) ].
```
Relative to the completely uniform product board, the distance is *exactly 1/2* for every m>=1. Each permitted board has P/Q >=1/2 since k<=m/2<m and p_k>p_m; the only deficit is the impossible odd half. Hence the one global parity read accounts for every order-one discrepancy but not the remaining finite bias.

## Exact asymptotic after reading parity
Under Q, J has Bin(m,1/2) law conditioned to be even. This is distributed as K+(K mod 2) for K~Bin(m-1,1/2); thus (J-m/2)/sqrt(m) converges to N(0,1/4), with bounded second moment. On m/4<=J<=3m/4, Stirling with a uniform relative O(1/m) error gives
```
R(J)=p_(J/2)/(2p_m) = sqrt(m/(2J))*(1+O(1/m))
R(J)-1=-(J-m/2)/m + O((J-m/2)^2/m^2 + 1/m).
```
The tail is exponentially small by binomial concentration (conditioning multiplies probabilities by at most two), and R(J)=O(sqrt(m)) globally since p_k<=1. Taking absolute expectations and using uniform integrability yields
```
TV(P,Q) ~ 1/(2 sqrt(2 pi m)).
```
This is the exact leading residual for all matched pairs observed, not a sparse-mark approximation, and explicitly separates the parity obstruction from the smaller weight-dependent effect. Checked the sign of P/Q-1 by exact integer central-binomial arithmetic for all even j and m<=500 (63,000 comparisons). The proof is independent of the source's computational hypothesis, not a claim about actual prime signs.

## Crosswalk
- [March tournament Pochhammer–Wallis fiber](https://github.com/eliottcassidy2000/math/commit/ac1292e697bbc45030b757821c31456e60733068) studies the same central-binomial factor; here its monotonic shifts yield exact crossover and Gaussian residual.
- [Balanced split/matching integral Smith seam](https://github.com/eliottcassidy2000/math/commit/e42f286c93e86fb281be8674b67c64264256f5f3) keeps the shared split/matching endpoints. Our law every product pattern, not just all-crossing patterns, refines its orbit count but is a different observable.
- [July tournament flip-rank shape](https://github.com/eliottcassidy2000/math/commit/dfd46d3b51b7af70d5847ddbff7ed47b6af7aec0) identifies the complementary matching as the four-vertex free carrier; actual pair signs are distinct from the four-class quotient. Here a single parity cut retains exactly half the named boards at every m, even when no tournament-isomorphism identification is made.
