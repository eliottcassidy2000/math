# The complete named-prime law of minimum fence repairs

Keep the [61-fence census and its Kruskal components](https://github.com/eliottcassidy2000/math/blob/fefad9ee11bf2bc8f1390f56d278574f3f95af43/research/gilbreath-minimum-fence-spanning-tree-count-and-seam-law.md). For a uniform minimum spanning tree let X_p count edges whose repair changes prime p. The exact range and mean for each p, now across *all* components, are:
```
p  min  max  mean
2  0  0  0
3  0  0  0
5  0  0  0
7  1  1  1
11  1  1  1
13  3  3  3
17  2  3  7/3
19  1  1  1
23  3  4  10/3
29  2  2  2
31  1  2  4/3
37  6  7  25/4
41  5  26  85/6
43  1  2  5/3
47  13  30  2773/140
53  10  44  1719/70
59  2  2  2
61  10  33  58/3
67  10  26  6823/420
71  16  55  13849/420
```
Every integer in each displayed range has positive probability. The means add to 152, the fixed total edit cost. The individual minima add to 87 and the maxima add to 242; they cannot be achieved simultaneously.

The [high edit inventory](https://github.com/eliottcassidy2000/math/blob/6568c50c61d9da46db22d4d8c01a2d6b4b9590c4/research/euler-gilbreath-minimum-fence-high-edit-inventory-law.md) includes a dependence that survives the entire tree: X17−2 = X23−3 = X31−1 = 2−X43 is one Bernoulli(1/3) variable. The two-edit charts never touch those four primes. In contrast X37=6+Bernoulli(1/4), where the Bernoulli comes from the ten-vertex two-edit chart.

## Exact marginals and range proof

For a Kruskal quotient component let L be its reduced unit-weight Laplacian and L_p the part from edges moving p. The probability generating function for that component is
```
 det(L+(x−1)L_p)/det(L).
```
Use the weighted matrix-tree theorem, retaining parallel named edges. All component choices are independent. The [standalone exact replay](https://github.com/eliottcassidy2000/math/blob/2d8937c215d9883ae43b6251f781afe1e713c09a/research/hadamard-gilbreath-fence-complete-prime-marginals.js) prints each coefficient vector with its common factor removed. It reconstructs the determinant polynomial by exact interpolation at positive integers; the probability of a coefficient is that coefficient divided by the sum.

The eigenvalues of L^(−1/2)L_p L^(−1/2) lie in [0,1], so each marginal is a sum of independent Bernoulli variables, including deterministic ones. Equivalently, the minimum is the number of components of the nonmoving edge subgraph minus one; the maximum is the rank of the moving edge subgraph. This gives the no-holes range without interpolation. Independence of the Bernoulli description is only a single-prime statement, not a joint claim about different primes.

## Why the full permutation chart has its three binomial blocks

The [full 24-chart law](https://github.com/eliottcassidy2000/math/blob/4c961f153dec2cdf33994bfa86974b31d34d5fba/research/cauchy-gilbreath-optimal-fence-single-prime-edit-distributions.md) has a representation-theoretic explanation and extends to the full permutation chart on any n marks. Weight the star transpositions moving a named mark by x; give the others weight 1. The Cayley Laplacian is xL_(S_n)+(1−x)L_(S_(n−1)), where these L's sum (I−transposition) over their subgroups. The former is central, so the two operators commute. By the ordinary symmetric-group content eigenvalue and branching formulas, for λ⊢n and μ⊢n−1 obtained by removing one corner, the eigenvalue is
```
 x·[binom(n,2)−content(λ)] +(1−x)·[binom(n−1,2)−content(μ)],
```
with multiplicity dim(λ)dim(μ). Here content sums column index minus row index over the Young diagram. Omit the trivial zero eigenvalue and divide the product by its value at x=1 for the probability law. For n=4, this gives precisely 3 + Bin(5,1/2) + Bin(9,1/4) + Bin(6,5/8). Its variance is 139/32. Since the total over the four named primes is fixed at 46 and the coordinates are exchangeable, *every distinct pair has covariance −139/96* within this component. The abstract full-chart formula is separate from the [forbidden-cell chart law](https://github.com/eliottcassidy2000/math/blob/21a80cf7793f9f27c3cfb33fcf23f1065394b1ac/research/riemann-forbidden-cell-fence-all-size-joint-tree-law.md).

These laws are about named repairs among optimal CRT fences, not actual consecutive-prime occurrence.
