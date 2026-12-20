# Two sequential separators beat every batch after a tied prefix

[Lagrange's batch theorem](https://github.com/eliottcassidy2000/math/blob/4042c6e51fd16354d0c840ae2d77bc9b6f78fdc7/research/lagrange-staircase-balanced-simultaneous-separators-trace.md) gives the tied-prefix rank-one derivative and the asymptotic gain of simultaneous separator selection. Sequential selection is already strictly stronger on a finite tied prefix, even though the batch is allowed to depend on all the active signs.

Take four active sites −3,−1,1,3 with signs −,+,−,+. (Translate by one to put the active sites on the even lattice if desired.) Read the inactive site 0, then read −2 after + or +2 after −. In normalized **raw** units the conditional mean absolute score of the sequential rule is
```
(784/225) C + (16384/2025) C² = 2.7411628342… .
```
The exact best batch raw score is lower:
```
(592/225) C + (8192/2025) C² = 1.7308345145… .
```
Here C=4/π²; halve both figures for the conditional TV-slope increment. This shows strict sequential advantage also when averaging over ties of this four-site active bank: use the sequential rule on the displayed prefix and use an optimal batch on every other prefix. It does not determine the leading growing-r sequential constant.

## Two-read formula and exact check

Use the signed reciprocal quantities
```
f_j = sum_a x_a/(a−j),
g_ij = sum_a x_a/((a−i)(a−j)),
D_ij = 2 g_ij f_i f_j − g_ii f_j² − g_jj f_i².
```
The rank-one derivative expands to raw score C f_i² z_i+C f_j² z_j+C² D_ij z_i z_j. With z_i fixed, the last-sign mean absolute score is max(C f_i², |C f_j²+z_i C² D_ij|). Here f_0=−4/3, f_±2=28/15, D_(0,−2)=16384/2025, D_(0,2)=−16384/2025. On both sequential branches the contribution of the selected separator has the positive larger magnitude. In a batch choosing (0,±2), one sign takes that larger term and the other falls back to C f_0².

For a global batch certificate, first note ∣f_j∣≤4/5 when even |j|≥8, since every denominator is at least 5 in magnitude. On |j|≤6, the absolute f_j values at radii 0,2,4,6 are 4/3,28/15,76/105,52/315, respectively. The unrestricted trace bound C(f_i²+f_j²) now rules out any pair with a site outside [−6,6], since C[(28/15)²+(4/5)²]<1.673. For the 21 unordered pairs in the strip the two-sign formula above gives the maximum only at (0,±2); for all other pairs it is less than 1.413. To reproduce those strict certificates, substitute the displayed rational reciprocals, evaluate absolute values and maxima by interval arithmetic on 0.40528<C<0.40529, and compare to the stated rational decimal bounds. Using just one separator cannot do better than a batch. The split branches take advantage of opposite signs of the mixed term: a simultaneous choice cannot make it constructive on both signs of the first separator.
