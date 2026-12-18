# A partial Cayley chart can force arbitrary odd radicals inside a binary alphabet

[Euler's sparse support theorem](https://github.com/eliottcassidy2000/math/blob/729d1d0f6aea7f3b08a64e65a67995fd89cb7924/research/sparse-additive-gauge-cayley-cycle-tests.md) applies when, after alignment, each permitted increment is present at every site. Missing whole increments retain a subgroup character. **Missing occurrences of a retained increment** are different: a partially observed chart can force an odd radical of arbitrarily large degree even on an elementary binary alphabet. At unobserved entries no weight is prescribed; they are not declared zero.

## Exact forest and Smith test

Use a finite abelian alphabet A with a positive rational diagonal observed, and any mask of off-diagonal directed edges with named increments d. Set E(x,d)=B(x,x+d)/B(x+d,x+d) on observed edges, and let k_d be the putative increment weight relative to the diagonal. A real gauge is exactly
```
E(x,d) = k_d U(x)/U(x+d)
```
on these edges. Choose any spanning forest of the underlying multigraph, keeping reverse edges distinct as readings. For each fundamental directed walk C, let a_C be its signed integer count vector of increment labels (against an edge's orientation means subtract its count). Let P_C be the corresponding product of the observed E factors. Then the sole equations on the k's are
```
product_d k_d^(a_C[d]) = P_C.
```
They are necessary by telescoping. Conversely, if they hold, solve for U on the chosen forest with root weight 1 in each component; the fundamental cycle equations force exactly the missing comparisons. V is then obtained from the diagonal. This proof keeps the same witnesses on all cycles rather than checking local feasibility independently.

Integral unimodular row and column operations on the cycle-label matrix give its Smith diagonal n_i. They change the cycle products and unknown k's by invertible integer monomials. Real positive feasibility requires exactly the new right sides on zero rows to equal 1, since positive real roots otherwise always exist. Rational feasibility additionally requires the nonzero-row right side to be a rational n_i-th power. Solving on the forest introduces no further roots. Thus rational descent in a partial chart is controlled by the **integer label-count lattice of physical cycles**, not necessarily by a subgroup's carry character. For full data the single-label orbit products supply extra relations; erasing occurrences can remove exactly those relations.

## Explicit root of arbitrary odd order in a binary group

Fix any odd q≥3 and m with 2^m≥2q. Use A=F₂×F₂^m and choose 2q distinct base points p_0,…,p_(2q−1), with indices cyclic. Put s=(1,0) and d_j=(0,p_(j+1)−p_j). Observe a cycle of length 4q: at each p_j toggle the first bit using a directed s edge, then step to p_(j+1) using d_j. Because there are 2q toggles and the base points are distinct, this is a simple circuit. Observe the physical reverse edge of each d_j step, but **not** of any s step. Include all diagonal entries.

Give weight 1 to every observed entry except one of the s edges, which has weight 2. The two-edge base circuits force k_d²=1, hence k_d=1 for every used base label. The long circuit then forces k_s^(2q)=2. Those parallel-edge circuits and the long circuit generate the whole cycle space of the non-isolated mask, so these equations suffice. Propagation gives a positive real gauge, but none rational. The compulsory radical has actual degree 2q by Eisenstein for X^(2q)−2. The odd part of the Smith torsion is exactly C_q: put the base 2-relations first and the long row last, with special-label coordinate 2q; localizing away from 2 eliminates the base coordinates. Already q=3 gives sixth-root degree in an alphabet of exponent two.

This is not a counterexample to the supported-subgroup theorem: a full Cayley chart would also observe the reverse s edge, adding k_s² to the relations. Nor is it a result about prime gaps. The proof is a marked multiplicative variant of the [partial tournament switching forest test](https://github.com/eliottcassidy2000/math/commit/940f0c2b1bb2a4312cce6cd2bebe79e890a5e803) but tracks signed integer label counts instead of a binary cycle sum.
