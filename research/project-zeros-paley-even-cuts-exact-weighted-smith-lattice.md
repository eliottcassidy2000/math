# Paley nine-clock weighted comparisons: the exact even-cut lattice

The [actual pair-cut fault law](https://github.com/eliottcassidy2000/math/blob/93f310d787372d6ac036aaa44804055dcd8fa262/research/erdos-paley-nine-wheel-actual-pair-cut-all-distances.md) uses only row-pair separation profiles. Here the edges of the named comparison graph carry arbitrary integer weights (not assumed invariant under rotation). A support z on the physical columns reads the weighted cut, one coefficient per edge that crosses z. The 18 rows are exactly the transpose of the 18-column residual Paley design used in the [pinned Petersen construction](https://github.com/eliottcassidy2000/math/blob/ef3042db3cd8332413e3ebc2cb0f2662b4e27f46/research/project-zeros-petersen-pinned-paley-fair-distance-ladders.md).

**Theorem.** The full nine-clock difference cuts generate exactly the lattice of **all even cuts on K10**, even though only 126 distinct nonzero difference supports occur. The Smith factors of its inclusion are

     1^8, 2^28, 4^8, 8^1.

After deleting the isolated physical column, its difference cuts generate the lattice of **all cuts on K9**, with factors 1^8, 2^28. In particular there is no odd-prime ambiguity, and just checking mod 2 conceals eight quartic channels and one octic channel in the full bank. The total index is 2^47 before puncturing and 2^28 after. This compares weighted reads on their own named coordinate sets, not reconstruction of the deleted star from the remaining edges.

## All even cuts: a general exact computation

For K_(m+2), m≥4 even, assign one anchor to the zero shore of each cut and call one further vertex v. The remaining m free signs x_i are in {0,1}; the sign x_v is the parity of their sum. Since the order is even, orienting the cut to omit the anchor preserves the parity condition. Change the edge basis to the stars at every nonanchor vertex plus the individual edges between nonanchor vertices. This is unimodular because each star has a different anchor edge. The coordinate functions of each cut in that basis are x_i, x_v, and the quadratic terms −2x_i x_j and −2x_i x_v.

Apply Boolean-subset Möbius inversion to the rows: the full evaluations on all Boolean words turn into the integer coefficients of their multilinear polynomials. This is an integer unimodular row change. The free linear columns give m pivots 1 and the free quadratic columns give binom(m,2) pivots 2. The degree ≤2 entries in the remaining columns can be removed integrally, since their degree-two entries are even and the degree-one pivots are units. Changes with sign ±1 in whole columns do not affect Smith factors.

For each subset T of size t≥3, the remaining row is

     (−2)^(t−1) · (1, 1_T).

Indeed x_v is the parity polynomial, and on x_i=1 the term 2x_i x_v is twice one minus the parity of the other free signs. Use +2 rather than −2 in the columns indexed by {i,v}. The triples yield, after dividing by 4, all differences (0,e_i−e_j) by holding two other points fixed, and one row (1,1_T). They form precisely the primitive kernel of the functional (y,z) ↦ sum(z)−3y. The row with t=4 contributes ±8 to that functional; all higher rows are divisible by 8. Thus those triples fill 4 times a primitive rank-m kernel, and one degree-four row supplies the last pivot 8. This proves the general full spectrum

     1^m, 2^binom(m,2), 4^m, 8^1.

For arbitrary cuts on K_(m+1), there is no parity coordinate v. The same star basis and Möbius inversion leave only m unit pivots and binom(m,2) pivots 2.

## Exact equality for the recorded Paley board

The [integer replay](https://github.com/eliottcassidy2000/math/blob/eccf4d590f960794b482b1b1bce1d903f6a03cea/research/project-zeros-paley-even-cut-lattice-replay.js) uses row and column Euclidean operations to compute the Smith factors of the explicit cut matrices. The eighteen ten-bit words have equal odd weight; their differences therefore have even weight, so their row lattice is included in the all-even lattice. The exact replay gives the same Smith factors as the formula with m=8, proving equality by finite index. The punctured equality also follows by projection: every subset of the remaining nine sites extends to an even subset by choosing the deleted bit, and projection forgets exactly its incident edges. The direct replay gives the same answer.

The source [threshold-intersection pair law](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M81603.lean#L21-L23) supplies local pair laws; the weighted comparison lattice here is an exact reconstruction model for one finite bank. The modulus-eight phenomenon comes from even parity and the first quartic coefficient, not from arithmetic Frobenius.
