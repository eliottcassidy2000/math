# Fixed quartic queries have a colored log–log correction

[Neményi's nonadaptive budget](https://github.com/eliottcassidy2000/math/blob/a5a0da815596de191b4db52387863377504e71cc/research/nemenyi-quartic-palette-nonadaptive-colored-partition-budget.md) prices t preassigned exact-probability queries. The leading factor is 6/(π²t²), but dividing the *one-query budget* by t² misses a correction. For fixed t≥1, set
```
L = log p,     β = (t+1)/2,
D_t = (1/2)log(2π) − (t/2)log(πt/6) − log 2.
```
The minimum common generator cap is
```
G_t(p) = [6p/(π²t²)] ·
 [ L² + 2β L log L + (2D_t−2)L
             + β²(log L)² + 2β(D_t+β−1)log L + O_t(1) ] .
```
For two fixed queries the log p log log p coefficient inside brackets is three, not two. This is a noiseless exact oracle budget, distinct from the adaptive or finite-sampling versions.

## Cheap tuple counts with the correct prefactor

Put A=π√(2t/3), y=A√w. The count p_t(w) of ordered t-tuples of partitions with total weight w is the t-colored partition number. The fixed-t [multipartition asymptotic, Corollary 1.4](https://arxiv.org/pdf/2607.09159#page=3) gives
```
p_t(w) = (t/24)^((t+1)/4) e^y / [√2 · w^((t+3)/4)] · (1+O_t(w^(-1/2))).
```
Taking discrete differences of the exponential times the power prefactor, as in the [one-color calculation](https://github.com/eliottcassidy2000/math/blob/58e63f366871ba68dae3370a2e849179bdf15a4c/research/heraclitus-quartic-palette-partition-budget-asymptotic.md), gives the cumulative count
```
M_t(w) = K_t e^y y^(−β) (1+O_t(y^(-1))),
K_t = (πt/6)^(t/2) / √(2π).
```
The cumulative count summed again through w−1 is M_t(w)·[2√w/A+O_t(1)]. Let w be the tier containing the Rth cheapest tuple, R=(p−1)/2. Then M_t(w−1)<R≤M_t(w), so both counts equal R to relative O_t(1/y). Subtracting the summed cumulative counts from Rw gives the sum of the R cheapest tuple weights exactly, including partial tiers. Its average is w−2√w/A+O_t(1).

The one-color inversion now uses x=log R and c=−log K_t. From x=y−βlog y−c+O(1/y) it gives y=x+βlog x+c+β(βlog x+c)/x+O_t(1/x). Therefore A² times the average tuple weight equals
```
x² + 2βx log x + (2c−2)x + β²(log x)²
                 + 2β(c+β−1)log x + O_t(1).
```
Finally, the sum of the R cheapest tuples divided by t lower-bounds the largest coordinate weight; the complete cyclic-orbit construction from the source achieves it within O_t(w). Reserving the empty harmonic code costs only one cutoff-level tuple. The resulting O_t(w)=O_t(log²p) generator discrepancy is smaller than the O_t(p) remainder. Multiplying by eight generators per weight unit and substituting x=log p−log 2+O(1/p) proves the formula. Setting t=1 recovers the independent single-query expansion.
