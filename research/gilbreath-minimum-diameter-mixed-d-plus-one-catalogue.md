# The shortest mixed depth-d catalogue has diameter 2^d+d−3

The [sharp deletion threshold](https://github.com/eliottcassidy2000/math/blob/7684307be39e9c8f1c288a7a311a967a4c01258/research/gilbreath-mixed-orientation-deletion-barrier-additive-log.md) leaves exactly d+1 labels at the largest size that can still have a mixed strict profile. At that size, the minimum integer diameter is **2^d+d−3**, attained uniquely up to translation and reversal of direction. The minimizing catalogue has only the top direction reversed. This is a finite integer-template statement, not an assertion about obtainable prime gaps.

## Integer integration, with one positive unit at every boundary

Fix the full direction word from the gap row to the singleton top. Set the top entry to 1. To reconstruct a row below, put 1 at its smaller end and successively add the entries of the row above as differences. Every actual positive integer triangle of that direction word is coordinatewise at least this recursive construction: the endpoint must be ≥1 and every positive difference is an entry of the row above. The diameter is the sum of the final gap row, so equality pins that gap row uniquely.

Track each constructed row in ascending order. An integration uses that row's entries either ascending (no direction change) or descending (a turn). The baseline obtained by always integrating ascending is b_m=(1,2,4,...,2^(m−1)) on length m. Every constructed sorted row is coordinatewise ≥b_m: each prefix sum of a permutation of an already larger sorted row is at least the sum of the corresponding number of smallest baseline entries.

If there is a turn at length m, the reversed baseline alone raises the first nontrivial entry of the next row by 2^(m−1)−1. The total excess over b_(m+1) is thus at least m−1, strictly greater for m≥3. Any existing total excess survives a step since the last entry is one plus the total of the preceding row. The first turn also leaves a **positive interior excess** (at the first nontrivial entry, not the last). It persists at an interior entry under further ascending integrations, so each adds at least one unit to the total excess: each interior excess is counted in at least two prefix sums. If another turn occurs, its reversed baseline alone contributes at least m−1 additional units without losing any existing excess, and again leaves interior excess.

The first possible turn is at m=2, because reversing a singleton changes nothing. If the first real turn occurs at length m, reaching the final length d therefore costs at least
```
(m−1) + (d−m−1) = d−2
```
above the constant-direction total 2^d−1. Equality requires a turn at m=2 and only ascending integrations after it. That construction begins with the sorted gap precursor (1,3,4) immediately after the turn; the only excess over (1,2,4) is one unit in the second-last entry. Under later integrations it remains one unit in the second-last entry and accumulates one unit per step in the last, yielding exactly d−2.

In the increasing orientation this is the explicit list
```
x_j = 2^j−1           for 0≤j≤d−2,
x_(d−1) = 2^(d−1),
x_d = 2^d+d−3.
```
Its Newton data are n_1=...=n_(d−2)=1, n_(d−1)=2, n_d=−1. It minimizes diameter, unlike the convenient wider construction that lowers the last point of a uniformly scaled geometric row.

The [integer fold height minima](https://github.com/eliottcassidy2000/math/blob/0660effabd000a0b1ec64026b830838c79468500/research/gilbreath-maximal-strip-clocks-minimal-positive-wall-lifts.md) motivate choosing the smallest admissible lift, while the [old triangular wheel height barrier](https://github.com/eliottcassidy2000/math/blob/9e7a3e37dc0f47b7c70b66d6ad8f5e146f1dae6e/research/gilbreath-pascal-wheel-one-mark-exact-quadratic-construction.md) tracks the boundary occupancy needed for independent residue tests. Here the boundary reset produces an exact interior excess, not a constraint on the actual prime-2 wall.
