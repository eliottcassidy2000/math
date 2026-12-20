# One-cross cliques have a Witt-index law, not a single linear cutoff

In the [rank-one binary flag model](./paley-octad-rank-one-idempotent-matrix-gluing-all-dimensions.md), require every pair of distinct flags to have disjoint endpoints and exactly one cross evaluation equal to one. For m flags, M_ij=α_i(v_j) has unit diagonal and M+Mᵀ=J+I. Conversely any such matrix of rank r is realized in F₂^r by rank factorization. Equal columns or equal rows would force both cross evaluations of such a pair to be one, so the factorization satisfies the disjointness constraint.

## Exact rank law
All these matrices realize the same quadratic form
```
q(x)=xᵀMx = w(w+1)/2 (mod 2),  w=weight(x).
```
The minimum possible rank of M is m−w(q), where w(q) is the maximum dimension of a totally singular subspace. Indeed ker M is totally singular. Conversely choose a totally singular subspace K of maximum dimension, extend its basis, and in that basis choose a bilinear form representing q with every column from K zero. This is possible: its diagonal entries are q on the chosen basis, its symmetric pair sums are the polar form, and all constraints inside K vanish. For a cross pair put the entire polar value in the column outside K. Transporting this bilinear form to the original basis yields one of the matrices M, with K in its kernel.

The polar radical is zero for even m, and span(1) for odd m. The quadratic Gauss sum is Re((1+i)^(m+1)), by summing ±1 over the weights. For even m=2k, its positive/negative sign gives split/nonsplit Witt index k/k−1, respectively. For odd m=2k+1, if q(1)=0 it descends to the nondegenerate quotient, and the radical adds one to the quotient Witt index. If q(1)=1, each vector in the quotient has precisely one singular lift; on any isotropic subspace these lifts form a linear section, giving maximum dimension k. The rank table is therefore:
```
m mod 8      0   1   2   3   4   5   6   7
minimum rank k  k+1 k+1 k+1 k+1 k+1  k   k
where k=floor(m/2).
```

In dimension n the exact maximum clique width is consequently:
```
n mod 4      0       1       2       3
maximal m    2n      2n−1    2n−1    2n+1
```
The first widths are 1,3,7,8,9,11,15,16. In particular the octad register at n=4 supports a one-cross clique of width eight, whereas the dimension-three register already supports seven. Rank alone could allow one extra in some cases; the missed bit is the sign of the quadratic Gauss sum. Compare the [zero-cross frames and both-cross affine boxes](./euler-binary-idempotent-clique-frame-and-ferrers-box.md), whose exact widths are n and 2^floor((n−1)/2). Only n=4 is identified with actual Paley octad switching classes.
