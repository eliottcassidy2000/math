# Unequal spacing and gauge do not beat the rotating cactus price

Take m marked names in a circular order, with arbitrary positive spacings v_j summing to 1. Let d^0_ij be clockwise distance on the circle of circumference 1, from i to j (so d^0_ii=0 and the step from j to j+1 is v_j). Allow arbitrary row weights μ_i≥0 totaling 1 and arbitrary real gauge offsets h_i. Form
```
 T_ij = K^(d^0_ij + h_i − h_j).
```
Whenever this is an eligible normalized price square, its least weighted column satisfies the **exact uniform rotating upper bound**
```
 R = min_j ∑_i μ_i T_ij ≤ (K−1)/(m(K^(1/m)−1)).
```
This strengthens the [circulant and log-balanced result](gauss-project11-cactus-balanced-log-optima-all-cyclic-sizes.md): the spacings may be unequal and the log row sums need not agree. It is also sharper within this class than the [general unequal-weight quadrature bound](gauss-project11-finite-unequal-price-quadrature-bound.md). It does not assert that every price square with bounded distortion has a circular order representation.

Let S_j=∑_i μ_i T_ij and U_j=K^h_j S_j. Moving from column j to column j+1 increases every clockwise distance by v_j, except for row j+1, where the distance wraps from 1−v_j to zero. Consequently
```
 U_(j+1) + (K−1) μ_(j+1) K^h_(j+1) = K^v_j U_j.
```
Multiply these identities after dividing by U_(j+1). Both the gauge factors and the column-score telescope cancel, giving
```
 K = ∏_j [1 + (K−1) μ_j/S_j]
   ≤ ∏_j [1 + (K−1) μ_j/R]
   ≤ [1 + (K−1)/(mR)]^m.
```
The last step is AM–GM. This proves the bound for K>1, with value 1 in the K=1 limit. The equally spaced rotation with uniform weights attains it. In fact equality for K>1 requires μ uniform and all S_j equal by strict AM–GM and the first inequality. The recurrence then gives h_(j+1)−h_j=v_j−1/m, so the gauged log matrix itself is the equally spaced rotation in this order. This pins down equality even when the representation started with nonuniform spacings.

The product identity uses the same oriented wrap once per column, not just inverse-pair sums. It is a finite selector pricing result, not integral descent.
