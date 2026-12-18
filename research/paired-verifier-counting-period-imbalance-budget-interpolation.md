# Counting periods with a limited imbalance budget

The [unit-imbalance estimate](https://github.com/eliottcassidy2000/abstract-structures/blob/23bc6755a9f0c1f0f11679d509c7d8f7d9862874/abstract-concepts/unbalanced-path-counting-clock-three-quarter-exponent.md) and [balanced Landau law](https://github.com/eliottcassidy2000/math/blob/bd39ea4d9bb4459810ca88250bc6cf345a923de0/research/paired-swap-binary-cover-counting-and-fiber-quasiperiod.md) interpolate when the unit-imbalance sector consumes only W of the N probes on each shore. At eventual cost period one, the log counting quasiperiod is at most
```
O(W^(3/4) sqrt(log(2W))) + log g(N−W).
```
Here g is Landau's function and the first term is zero if W=0. At zero defect balanced components are free of the balance equation, so the exact series is the unit-imbalance matching series times the product of balanced factors (1−z^c)^−1. Their possible orders divide the lcm of c, with total size N−W. The product has no zeros at finite points where it is defined, and therefore cannot cancel any unbalanced pole; in particular all large prime orders from a planted unbalanced construction survive even if the remaining budget is used for balanced components. The converse need not hold: the unbalanced series might vanish at some balanced roots of unity. Finite discrepancies between exact and optimal covers do not affect eventual pole orders.

Consequently W=o(N^(2/3)) gives an imbalance contribution below the balanced scale sqrt(N log(2N)). In the other direction a budget W≫(N log(2N))^(2/3) can already produce unbalanced log periods larger than the balanced scale, by the Ω(W^(3/4)) construction and padding. The logarithmic transition window is not closed. This compares orders of growth only, not the finer Landau/RH threshold.
