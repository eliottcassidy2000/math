# Primewise layers can overrun even the optimized source entropy budget

The [four-coordinate layer example](./absolute-shtuka-source-fractional-height-common-layer-test.md) showed that equal column masses need not glue local layer laws. This version strengthens the diagnostic: separately admissible local laws can exceed the **maximum** of the actual Lean entropy expression on the fixed support and with the common prescribed masses. Therefore one cannot remove common-layer compatibility merely by optimizing the transport. The construction does not claim that these independently chosen reductions define the source's arithmetic object.

Use one matrix with identity block and two added columns `(1,1,1,1)^T` and `(0,P,Q,P+Q)^T`, where P=2⁶=64 and Q=3⁴=81. As before a layer starts with two coordinate axes; denote it by its two missing axes. Both added columns increase rank, and the magnitudes of the marked determinants are
```
missing axes   12  13  14   23   24  34
det magnitude   P   Q  P+Q  Q−P   Q   P .
```
With mass 1/2 each on missing pairs 12 and 34 at prime 2, the expected defect is 6. With mass 1/2 each on 13 and 24 at prime 3, the expected defect is 4. Both laws have the same initial axis dimensions 1/2 and added rank increments 1 and 1. The sum of these two priced local defects is log(PQ)=log 5184. Other prime contributions, if any, are not needed for the test.

## Exact entropy dual on this board

The identity mass is 1/2 in each row, forced by its unique allowed entry. The remaining mass 1/2 in row j is split among the two extra columns, and the total going to each extra column is 1. Let y=(0,P,Q,P+Q). The height cost `w082968` for any feasible w is bounded by
```
4 log 2 + (1/2) Σ_j log(1+t y_j) − log t       (every t>0).
```
In fact this is the exact optimum after minimization over t. For a proof, subtract the fixed binary split entropy 4 log 2; writing the two extra masses in a row as (1/2)(1−s_j,s_j) reduces to the binary Gibbs variational formula with weights (1,t y_j), then subtract the total weighted log t. Equality is attained by the Gibbs choices s_j=t y_j/(1+t y_j) at the unique t solving Σ s_j=2. Interior existence follows from three positive y_j and monotonicity. Equivalently the minimum solves `PQ(P+Q)t³−2(P+Q)t−2=0`.

Even the nonoptimal choice t=1/(P+Q) suffices. The (1+P/(P+Q)) and (1+Q/(P+Q)) factors sum to 3, so their product is at most 9/4. The bound becomes log(24√2(P+Q)). In exact integers,
```
5184² = 26,873,856 > 24,220,800 = (24 √2 · 145)².
```
Thus no supported transport with those prescribed column masses can pay the separately selected local defects. This test uses literal identity columns, successive ordered joins, and the exact `M64137` entropy expression, not a surrogate determinant product. The marks still live on the three perfect matchings of a four-vertex board. Transport preserves rows and masses, but the local comparison must also prevent selection of incompatible complementary pairs across primes.
