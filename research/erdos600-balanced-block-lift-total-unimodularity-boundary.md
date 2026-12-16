# The exact universal criterion for balancing multiple footprint budgets

The [two-footprint interval lift](https://github.com/eliottcassidy2000/math/blob/7e8493e99396d1cf199cfcd3287d8cd2d568823f/research/erdos600-two-footprint-balanced-per-link-lift.md) is an instance of an exact classification on one shore. The consecutive-ones ordering is sufficient, not necessary.

Fix one class of n equivalent rows. It sees d blocks. Write the prescribed holes in block j as n q_j+r_j with 0≤r_j<n. Each row gets the baseline q_j, and a binary extra vector x∈{0,1}^d. A 0–1 matrix A specifies the sums of extras that must be balanced over all rows: a constraint row names a subset of blocks. The problem is to write r as a sum of n such binary vectors, with every Ax lying coordinatewise between floor(Ar/n) and ceil(Ar/n). This is the universal balanced-margin problem required for the cyclic block realization.

**Theorem.** Every n,r admit such a decomposition iff A is totally unimodular (every square minor is 0 or ±1).

**Sufficiency.** Let L=floor(Ar/n), U=ceil(Ar/n). More generally suppose r∈Z^d, 0≤r≤n, and nL≤Ar≤nU with integer L,U. To extract one row x, require
```
  0 ≤ x ≤ 1,    0 ≤ r−x ≤ n−1;
  L ≤ Ax ≤ U,  (n−1)L ≤ Ar−Ax ≤ (n−1)U.
```
The point r/n is feasible, and stacking A, −A and signed identity rows preserves total unimodularity. The bounded polytope with these integer right sides has an integral vertex. Extract that vector and induct on n. Uniform integral floors/ceilings in the physical problem follow because the balanced sums straddle their common average.

**Necessity.** If an invertible square submatrix B has |det B|>1, choose a noninteger y∈B^−1 Z^k. Remove its coordinatewise integer parts to get z∈[0,1)^k, still noninteger with Bz integral; extend by zeros on other columns. Clear its denominators by n and set r=nz. For the rows of A defining B, every decomposing binary vector must give exactly Bz, since floor and ceil coincide. Columns outside B must stay zero because their totals are zero. Invertibility forces each of these binary vectors to equal the noninteger z, a contradiction. One can take n dividing |det B|. A determinant-two obstruction therefore needs only two physical rows. The three-footprint example is B with rows 110,101,011 and z=(1/2,1/2,1/2).

Apply the theorem independently in each row and column class, including all required subset sums in the corresponding incidence matrix. The [balanced block realization](https://github.com/eliottcassidy2000/math/blob/063d986dfec07fbd479926016e4144a984719fd2/research/erdos600-exact-footprint-bins-and-balanced-lift.md) then glues the two margin assignments, provided all relevant class matrices are totally unimodular. Failure of TU gives a counterexample to a universal guarantee, not a rejection of every fixed budget on that support. This distinguishes when to trust class totals and when to keep named row choices in the isolated-page search.
