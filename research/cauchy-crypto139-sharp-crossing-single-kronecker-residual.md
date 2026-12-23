# 000139 — sharp crossing residual for one Kronecker product

Cycle 180/223. Read pinned [README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000139-p-needs-superlinear-circuits/README.md) and [crossing.tex one-bit identity](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000139-p-needs-superlinear-circuits/tex/crossing.tex). The source writes two crossing binary equality wires as one horizontal product minus one vertical product. Here determine the best ordinary flattening rank of the residual when there is precisely ONE horizontal Kronecker product, for any alphabet dimension and any field. This is not a circuit lower bound or the source's multi-site halving argument.

## Exact rank theorem including singular ranks

Let V=K^n, S:V⊗V→V⊗V be the factor swap. For n×n A,B of respective ranks a,b, put r=min(a,b). Then
```
 rank(S−A⊗B) ≥ n²−r(r+1)/2.
```
The minimum over matrices with those ranks is exactly the right side. Moreover, if a≤b equality holds precisely when ABA=A; if b≤a the dual condition is BAB=B. In particular the unrestricted minimum is binom(n,2), attained precisely for invertible A and B=A^(−1). This isolates the equality issue from the peer's broader [one-sided operator-algebra exchange theorem](https://github.com/eliottcassidy2000/math/commit/fe7799a10dab12d428311e69a69473bd961c77be), where the horizontal operator can be a sum rather than one product.

Proof: right multiplication by S preserves rank; identify kernel vectors of I−(A⊗B)S with matrices X satisfying X=A X^T B^T. A change of variables X'=P X Q^T replaces (A,B) by (P A Q^(-1), Q B P^(-1)). By independent bases reduce A to diag(I_a,0). Then X=[Y Z;0 0], and the equation is
```
 Y=Y^T B_11^T,       Z=Y^T B_21^T,
```
so the kernel dimension equals that of Y^T=B_11 Y. Swapping shores if necessary makes a=r. The following lemma bounds that latter dimension by r(r+1)/2, with equality iff B_11=I_r, which is exactly ABA=A in the original chart.

Lemma: for ANY r×r C, the space of Y with Y^T=CY has dimension at most r(r+1)/2, with equality iff C=I. Work over an algebraic closure for triangularization (kernel dimension unchanged by extension); replace C by an upper triangular similar matrix and Y by the corresponding congruence so the equation persists. The strict lower entries are determined by the upper entries including diagonal: for j>i,
```
 Y_ji = Σ_(k≥i) C_ik Y_kj.
```
Solve in descending column i; every unknown lower RHS entry has column j>i already solved. This proves the bound. In the equality case every upper-triangular assignment is feasible. The diagonal equation at i reads Y_ii=C_ii Y_ii+Σ_(k>i) C_ik Y_ki. Lower entries in column i depend only on upper entries in strictly later columns, so freely varying Y_ii forces C_ii=1. Moreover Y_ki depends with coefficient one on the upper entry Y_ik and is independent of the other upper entries of row i, since its later-column lower RHS entries use upper rows≥k. Varying Y_ik forces C_ik=0 in the diagonal equation. Thus C=I. Conversely for C=I exactly the symmetric matrices solve it, in every characteristic. Finally nested diagonal projections of ranks a,b realize ABA=A when a≤b, proving attainability.

## Exact crossing-product expression and binary integral behavior

The elementary wedge identity in coordinates is
```
 δ_wz δ_xy = δ_wx δ_yz − Σ_(i<j)
 (δ_wi δ_yj−δ_wj δ_yi)(δ_xi δ_zj−δ_xj δ_zi).
```
It follows by expanding the sum. The horizontal product is one term; its residual has exactly binom(n,2) vertical rank-one terms, both sufficient and necessary even when the first horizontal term is allowed arbitrary coefficients. One-bit n=2 reproduces the source's single negative product. For n=3 the best price is 3 rather than one; n=4 price 6; alphabet dimension 8 price 28. These are ordinary rank counts, not logarithmic wire bits or the optimized multi-site sum in the source.

Over F₂ the two signs coincide but the wedge still has independent (i,j) coordinates, so the rank formula is unchanged. Over Z the identity decomposition already has primitive ±1 generators: S−I decomposes into 2×2 exchange-minus-identity blocks on each opposite off-diagonal pair, with Smith factors one repeated binom(n,2) and zeros otherwise. This is why infinitesimal sign loss cannot by itself repair the count.

Exhaustive rank replay over F₂: n=2 all 256 ordered matrix pairs, minimum rank1, exactly 6 equality pairs (all B=A⁻¹). n=3 all 262,144 ordered pairs, minimum rank3, exactly 168 equality pairs, again all B=A⁻¹. Zero disagreements with the unrestricted equality condition. Rank-prescribed case follows from the symbolic proof rather than extrapolation.

## Archive joins and incoming peer

- [S42 swap-cone rank ledger](https://github.com/eliottcassidy2000/math/commit/864519e809d62fd17847f54a579f044e38202f4a) distinguishes actual cycles from the dimensions of their fillings. Here symmetric kernel rank is exact and its complement is an exterior-pair rank, with a marked generalized inverse controlling equality.
- [December damaged swap-star exterior loss](https://github.com/eliottcassidy2000/math/commit/81bb441a459d0a1a80774b76068a0da9c9adbbb0): lost coordinates and mixed linear relations contribute adjacent binomial terms. In our crossing the exact rank n²−r(r+1)/2 separates lost rank from the symmetric kernel and shows why a partial inverse is the relevant repair.
- [Golay half-swap and 24-cell transport](https://github.com/eliottcassidy2000/math/commit/1bfa664c81b0d64aec5c35e8aa86df224de8acb2) warns against matching ranks without a physical lift; our equality characterization demands ABA=A rather than merely equal ranks.
- Peer one-sided operator algebra swap theorem above is the wider common-flag setting. The current five-leg fixed-deck and Bott/Clifford results emphasize the same distinction: the actual simultaneous multiplication constraints, not individual rank profiles, decide cancellation. Unlike a fixed-deck similarity observer, our tensor residual reads the generalized-inverse transport directly.

Next ask for the optimum residual with a fixed budget of multiple horizontal products, where the current one-product equality proof does not apply. No claim of improved general circuit complexity, P≠NP, or an arithmetic conjecture.
