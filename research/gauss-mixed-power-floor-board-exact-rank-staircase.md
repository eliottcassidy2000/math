# Mixed-power floor boards have an exact Smith staircase

Extend the [ordinary floor boundary and divisor-balance board](https://github.com/eliottcassidy2000/math/blob/8adac7e42c333f6ecbac9d79c96f9290ea1db358/research/gauss-floor-reciprocity-divisor-balance-unimodular-board.md). Put
```
K^(a,b)_(ij) = 1[n divides i^a j^b],       1≤i,j<n,
L = max(a,b),     n = product p^e.
```
For all positive integers a,b and n≥2, all nonzero Smith factors are 1. Their number is
```
n squarefree:      2^ω(n)−2;
n nonsquarefree:   ∏_(p^e||n)(1+ceil(e/L)) − 1[a=1] − 1[b=1].
```
This is an exact rank over every field. For any fixed L the rank sees only the maximum exponent and whether one side stays linear, though the number and positions of zero products generally depend on both exponents. If a is odd this entire matrix is the complement fold of floor(i^a j^b/n): add the (n−i,j) entry and subtract (i^a+(n−i)^a)j^b/n−1. The quotient subtracted before the −1 is an integer. If b is odd instead, fold columns.

## Proof

First include the zero element as a row and column. Group equal valuation types locally in each prime-power ring. The local full block indexed by capped valuations 0≤s,t≤e has entries 1[a s+b t≥e]. Its distinct row supports are nested suffixes, starting at the column thresholds max(0,ceil((e−a s)/b)). If a≤b, that sequence runs from ceil(e/b) down to zero without skipping. If a≥b, each step strictly drops the positive threshold until reaching zero at s=ceil(e/a). So the exact number of distinct rows is 1+ceil(e/L). Select one column at the beginning of each successive suffix. After ordering rows and columns this gives a unit triangular minor of that size. Since there are no other row types, all nonzero Smith factors are 1.

CRT gives the full table as a tensor product of these local full tables before compression (and after expanding the repeated valuation types). Its nonzero Smith factors are all 1 by tensoring integral basis changes. The distinct global support rows are all independent and have a unit minor: the supports are nonempty products of local suffixes, and the selected local minor tensors to the required global minor.

To restore the index range of the sums, delete the row and column of the distinguished zero element. If n is not squarefree and a≥2, a nonzero residue has a-th power zero, so the all-ones zero row is duplicated among the retained rows; b≥2 gives the same for columns. If exactly one exponent is 1, use the duplicate on the nonlinear side and remove the singleton row or column on the linear side. This deletes one member of the independent compressed row basis (or its transpose); its unit triangular minor still gives all unit Smith factors, e.g. via the tensor-product minor, which includes representatives of every distinct row. If both exponents are 1, the ordinary proper-divisor zeta block gives the rank drop of two. For squarefree n, the boundary condition depends only on whether each coordinate is zero mod each prime, so any exponents give the same ordinary block and the same drop of two.

## The balance shapes have different arity signatures

With a,b≥2, a prime still has no proper zero-product entries. For p³ the rank drops from 3 at L=2 to 2 at L≥3. For p²qr it is 8 for every L≥2. Unlike the scalar cube-zero count, these tensor ranks are independent of the numerical prime labels within each shape. The Boolean plateau ∏(1+ceil(e/L))=2^ω(n) starts exactly when L reaches the largest local exponent. The two complementary floor directions, the arity staircase, and the quotient F=U+S are different reads of the same valuation box, not identities between their raw totals.

This is a finite linear-algebra and floor dictionary, not an algorithm for recovering cryptographic factors.
