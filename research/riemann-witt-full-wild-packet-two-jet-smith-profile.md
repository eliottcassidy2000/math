# Full wild Smith profile of a complete residue packet with two jets per center

Let p be an odd prime, v≥1, and take the p centers c_i=p^v a_i, with the a_i exhausting the residue field mod p in any order and with arbitrary integral lifts. Read value and first Hasse derivative at each center for polynomials of degree <2p. The full Smith exponents are
```
0, 0, v, 2v, …, (p−2)v,
(p−1)v+1, (p+1)v, (p+2)v, …, (2p−2)v, (2p−1)v−1.
```
For example the 5-center case at depth one gives 0,0,1,2,3,5,6,7,8,8. The 3-center depth-one case gives 0,0,1,3,4,4, not the tame 0,0,1,2,4,5. This strengthens the [worst-loss reciprocal law](https://github.com/eliottcassidy2000/math/blob/53f515782d0b5340119f6da34ace1978a887a402/research/riemann-witt-multicenter-hasse-worst-loss-local-reciprocals.md) and is complementary to the [tame jet-histogram result](https://github.com/eliottcassidy2000/math/blob/bd824b3ebf6bed21733e606653c5f2e592b09914/research/witt-many-center-tame-hasse-smith-by-jet-histogram.md).

## Integral elimination

Set P=p^v and F(y)=∏(y−a_i). Apply the ordinary inverse Vandermonde independently to the value and derivative rows. These changes are unimodular, since the a_i have pairwise unit differences. The column of x^j now reads the coefficients of P^j y^j mod F and of j P^(j−1)y^(j−1) mod F. For 1≤j≤p−1, the derivative coefficient in degree j−1 pivots with valuation (j−1)v. It has no other derivative support, and its own value entry is an integral multiple of the pivot. All columns of higher degree have integral pivot quotients in that row. The constant has its own value pivot. Clear these p pivots.

The remaining p columns are j=p,…,2p−1. Let U_(j,l) be the coefficients of y^(j−1) mod F. After clearing the pivots, the top remaining derivative coefficient is j U_(j,p−1)P^(j−1). The value coefficients in degrees 1,…,p−1 are those of
```
P^j [ (y^j mod F) − j Σ_(l=0)^(p−2) U_(j,l)y^(l+1)/(l+1) ],
```
discarding the constant. Factor P^j from each column and multiply the remaining derivative row by P to examine the normalized integral matrix.

Since F≡y^p−y mod p, the first p−1 normalized value columns form a diagonal unit matrix modulo p in increasing degree: column p has value y, and column p+i (1≤i≤p−2) has value y^(i+1)/(i+1). Their normalized derivative entries are all divisible by p; the entry of column p is exactly p. The last column, j=2p−1, has a normalized derivative entry which is a unit. The normalized square determinant is therefore a unit.

## Determinantal ideals

Write W(q)=vΣ_(j=p)^(p+q−1)j. For 1≤q<p, using the first q columns, the derivative row and q−1 value rows can attain valuation W(q)−v+1: use the normalized derivative entry p in column p and the independent normalized value columns for the other columns. One can choose the value-row combinations integrally so that their restriction to the first q columns selects individual columns, since those value columns extend to a unit basis. The lower bound is equally sharp. A value-only minor costs ≥W(q). A derivative minor avoiding the last column pays at least one digit in its normalized determinant, so costs ≥W(q)−v+1. And including the last column costs at least (p−q)v in extra column valuation; even with the derivative row it therefore cannot go below W(q). For q=p the normalized determinant is a unit, so its valuation is W(p)−v. Differences of these valuations give the claimed p remaining exponents. The argument depends only on the residues of the normalized centers.

Exact p-adic elimination independently reproduced the formula for p=3,5,7,11 and v=1,2,3. It does not assume that this local comparison produces arrows between distinct primes.
