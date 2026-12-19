# An exact integral product search without assuming a determinant-one pair

The [six- and seven-column product theorem](./absolute-shtuka-projective-prefix-exact-six-seven-global-product.md) and [Euler's eight-column result](./absolute-shtuka-projective-prefix-exact-eight-global-product.md) use a determinant-one pair to reduce to finitely many coordinates. There is an exact fallback once the candidate product passes that bound: keep a minimum pair determinant as a nontrivial integral chart. This produces a finite complete certificate for any finite product bound.

## Keep the residue of the nonunit chart

Fix N≥3 and a candidate total absolute determinant product P>0, and require every column primitive and every pair nonparallel. Among the E=binom(N,2) pair determinants, the minimum absolute value d is at most P^(1/E), and d divides P. Choose such an ordered pair. By an integral unimodular transformation put its first column at e₁ and, after a sign choice and an integral shear fixing e₁, put its second at (a,d), with 0≤a<d and gcd(a,d)=1. There are only finitely many (a,d) to test; for d=1 this is the familiar determinant-one chart.

For an additional column (x,y), put z=ay−dx. Its determinants against the two marked vectors are y and z. Thus y and z are nonzero signed divisors of P, |yz| divides P/d, and
```
ay ≡ z (mod d),   x=(ay−z)/d,   gcd(x,y)=1.
```
The minimum-d choice permits the additional pruning |y|,|z|≥d, and the same bound for every later pair determinant. There is no loss in choosing y>0 for these additional columns. Enumerate the finite list of (y,z), then add columns in list order, rejecting an extension whose pair determinants vanish, are too small, or have product not dividing the remaining budget. At full size the budget must be exhausted. Conversely every retained frame has product precisely P and consists of primitive columns. This handles nonunit charts exactly rather than silently excluding them.

## Deletion budgets speed up the same search

If M_(N−1) is any proved lower bound for the global product on N−1 columns, then the product of the absolute determinants incident at any named column is ≤P/M_(N−1): deleting that column leaves precisely the complementary product. The incident product only increases during the search. This prunes the chart anchors as well as all other candidates. Multiplying the N deletion inequalities also gives the universal bound P^(N−2)≥M_(N−1)^N. More generally multiply over all s-subsets to get P^binom(N−2,s−2)≥M_s^binom(N,s).

For a quick constructive nine-column upper bound, append (1,−2) to Euler's eight-column minimizing frame. The new determinants against (0,1),(1,−1),(1,0),(1,1),(1,2),(1,3),(2,1),(2,3) have sizes 1,1,2,3,4,5,5,7, so the extra product is 4200. This gives P=39,191,040,000, or 15 times the separate local product 2,612,736,000. Several one-column extensions tie at this factor. This is an upper bound, **not** a nine-column optimum claim.

The [fixed-prime rank-two Ferrers tree](./absolute-shtuka-rank-two-minor-valuation-ferrers-tree.md) retains a projective digit at a nonunit seam; here a mod d is the necessary residue in an integral HNF chart. The [primewise synchronized quota example](./absolute-shtuka-rank-two-synchronized-quota-plucker-obstruction.md) supplies a 4-point consistency condition, while the current search keeps all pair minors in one basis. The [Petersen marked-port atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-weighted-degree-summary-and-marked-port.md) illustrates the separate need to keep boundary labels when normalizing a carrier. No global height theorem follows.
