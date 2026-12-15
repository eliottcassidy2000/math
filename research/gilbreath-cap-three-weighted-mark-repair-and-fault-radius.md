# Cap-three Gilbreath: exact weighted mark repair and fault radius

The [cap-three fibre theorem](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-cap-three-wall-fibres-record-zero-runs.md) isolates the fourth state of the marked K4 comparison: parity is fixed by the desired wall, but the middle mark distinguishes heights 1 or 2 from heights 0 or 3. It characterizes the valid middle-mark sets by intervals that each need a hit. The next step is to price joint repairs and erasures rather than optimize each interval independently.

## Exact weighted repair, even with erasures

Fix a finite cap-three chart and a desired binary wall. Enforce its forced prefix; for an all-zero wall the sole completion is zero. On the remaining sites let M be the existing middle marks, let c_j≥0 be the cost to promote an absent mark, and let e be a budget of adversarial erasures of *free* marks (the prescribed prefix is protected). For every essential interval I not already containing a protected mark set d_I=max(0,e+1−|I∩M|). Robustness requires at least e+1 freely erasable marks in each such interval. Indeed an adversary can erase the entire set of free marks in any one deficient interval, and cannot do so to any interval meeting the threshold. Deleting existing marks never helps at nonnegative cost.

With A the incidence matrix of the intervals versus the promotable sites, solve
```
min c·x,   Ax ≥ d,   0 ≤ x ≤ 1.
```
This is exact, not a fractional relaxation. Delete unavailable columns first, preserving the order. Each row still has consecutive ones. For the transpose, the Ghouila-Houri test holds: in any subset of rows (sites), alternate signs in order, so the signed sum in every interval column is 0 or ±1. Therefore A is totally unimodular; appending ±identity and using integral constraints gives an integral optimum or a certificate of infeasibility. The dual is
```
max d·y − sum_j z_j,   A^T y − z ≤ c,   y,z ≥ 0.
```
For integral prices there is an integral optimal dual as well, by the same argument. Thus a nonnegative combination of interval deficits, charged only for reuse beyond a site's price, certifies the exact required budget. If a larger interval was dropped because it contains a smaller one, the robust uniform target e+1 allows exactly the same deletion; all these statements also allow nonuniform demands if one keeps every row not implied by another.

## Nearest failure is another ordered computation

With no promoted marks and arbitrary nonnegative per-site erasure costs, the exact cheapest way to spoil a currently valid fibre without touching the prefix is the minimum over intervals with no protected mark of the total cost of their existing marks. A single interval achieving the minimum gives the attack, and any attack must empty one interval. An empty collection means infinite cost. The two optimization directions use the same named intervals but different operations: min over interval sums for failure; one simultaneous integral cover for repair.

This gives a deterministic certificate on every finite cap-three chart, including infinitely many charts examined by prefixes. It neither caps the actual prime-gap column nor assumes independent prime marks. The potential prime-side application is to use exact weighted prices for which marks can be promoted or erased without contradicting an independently proved arithmetic constraint.
