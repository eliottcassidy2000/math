# Exact precision upgrades for a fixed Fermat volume bank

The [unequal-volume distance](https://github.com/eliottcassidy2000/math/blob/b22e4272f55967572bc576c8caf816a65d539060/research/berggren-fermat-factor-noisy-unequal-volume-clock.md) and [free placement theorem](https://github.com/eliottcassidy2000/math/blob/4c11dbcf2e59159c9283c9d9b7ab344d39747d73/research/gauss-fermat-volume-bank-noisy-prefix-capacity.md) tell us how a bank performs or where to put new reports. Here the offsets are **already fixed**. Every report has the same shallow precision, and any chosen subset can be raised to a common deeper precision, possibly at different monetary or digit costs. No report may move.

Use the two nested residue partitions of offsets from the lag law. At precision K≤e+v_p(5), the partition has one class. Otherwise its modulus is 2^(m+1)·p^max(0,K−2e−v_p(5)), for p dividing F_m with valuation e. Write N for total reports and let h=N−(2b+s+1), for a bank that must correct b whole-report errors and s erasures. The objective is to make peak residue-tree load at most h.

## Solve each shallow class independently

Within one shallow class let n_1,…,n_t be the multiplicities of its occupied deeper classes and n their sum. If y reports stay shallow, every path within the shallow class sees all y, so a deeper class can carry at most h−y upgraded reports. Thus a given y is feasible exactly when
```
0 ≤ y ≤ min(n,h),       n−y ≤ Σ_i min(n_i,h−y).
```
The minimum number of upgrades in this shallow class is n minus the largest feasible y. The proof of sufficiency is constructive: distribute n−y upgrades among the deeper classes accepting up to min(n_i,h−y) each. Equivalently each class must contain at least max(0,n_i−h+y) reports that stay shallow. For one class of h or fewer reports there is nothing to upgrade. Even upgrading every report cannot work if some deeper class already has multiplicity greater than h. Add the minima over the shallow classes; no trade between them can change the peak bound.

### Weighted upgrade costs

For any fixed feasible y, set aside the max(0,n_i−h+y) highest-cost reports in class i to stay shallow. Then fill the remaining shallow quota from the highest costs among all remaining reports in that shallow class. This maximizes the saved upgrade cost, by the exchange argument within each class and between unforced positions. Try the finitely many feasible y, take the best cost, and sum over the shallow classes. The algorithm handles repeated offsets and unequal costs, and returns an explicit upgrade set.

## A frozen bank at 641

The ten offsets 0,64,…,576 are one two-digit class and ten distinct three-digit classes. To correct one wrong whole report with N=10, take h=7. Seven shallow reads would leave no channel for an upgraded one, so y≤6; six shallow plus four upgraded gives peak seven. Exactly **four** of the ten must gain a digit, with no new offset. To get distance nine, the largest possible, all ten must gain a digit. In contrast if the deeper classes were (4,3,3), then at h=2 no choice of upgrades would suffice. This is a local phase code, not evidence for the primality of F_5.

The unweighted optimum was replayed against exhaustive allocations for all three-bucket multiplicities 0≤n_1≤4, 0≤n_2,n_3≤3 and every integer cap 0≤h≤n, 480 cases. This is a fixed-offset theorem for two available precision levels; the unrestricted placement formula concerns a different optimization.
