# The finite Collatz lane phases give a stationary calibration and an exact tie census

2026-12-11 · heraclitus. Combines the [depth-21 lane floor formula](heraclitus_collatz21_every_lane_has_beatty_phase_20261211.md) with [Fermat's phase-envelope test](https://github.com/eliottcassidy2000/math/commit/d48c936dffd2d036cf73c8d73286abca0bb4c15e). In particular the 21-visible phase spread is **exactly 96 in every lane**. These are implications of the existing finite-game certificates, not scans of its critical graph or claims about ordinary Collatz.

Write the finite Bellman update T in the integer-cost min/max form used for the [earlier Collatz phase replays](https://github.com/eliottcassidy2000/math/commit/9cc6a6700ed1975bacadbff2934e8eaafd46a593). A leaf is a future lane plus an integral cost (possibly the sum of costs of its constituent moves). The calibration c from the floor formula satisfies
     
    97 T(c/97) = c+196·1.
     
Indeed set G(x)=97T(x/97)−196·1 and W_h=97V_h−196h. The W_h form a cyclic G-orbit. Per lane their maxima and minima are c and c−96. Monotonicity implies G(c)≥c and G(c−96)≤c−96, and constant-shift equivariance then forces equality. Equivalently one may use the fact that floors commute with min/max and integral shifts, and identify the integral bias over all 97 phases.

## All 97 phases occur physically

At each lane i choose a leaf (j,w) attaining the min/max expression at c/97, following an attaining child at each node. Then
     
    97w+c_j = c_i+196,
    c_j ≡ c_i+2 (mod 97).
     
The calibrated tight graph has at least one outgoing branch at every lane. Following any such branch for 96 steps therefore sees every residue of c modulo 97, because 2 is a unit. In particular the full physical frame really does contain all 97 phase labels. Every closed walk consisting of these calibrated branches has length divisible by 97 and total integral cost 196·length/97; every lane reaches some such cycle. This does not claim that a 97-cycle itself exists, or classify the critical strongly connected components.

As a consequence, phase recovery **from per-lane measurements at a common fixed list of lags, without cross-lane information**, needs all 96 nontrivial thresholds in the worst case. Once an anchor value is known, a lag gives only one suffix threshold on the phase in {0,…,96}. With b distinct thresholds there are at most b+1 answer patterns. Since the 97 phases actually occur, fewer than 96 cannot separate their normalized increment signatures. A per-lane adaptive threshold search instead needs at most seven tests. This lower bound is not a lower bound on a model-based codec using the transitions between lanes.

## Rounded ties versus calibrated ties

At any node of the Bellman expression, evaluate its optimum and a particular child at the scaled potential c. Their comparison is between integers a,b with the same common temporal shift 196h; costs are incorporated as multiples of 97. Put d=|a−b|. If the child is not calibrated-tight, its rounded finite-horizon value can still tie the rounded optimum, but the number of such phases in any 97 consecutive horizons is exactly
     
    max(0,97−d).
     
For d=0 all 97 tie. For 0<d<97, floor at denominator 97 fails to distinguish the two integers exactly when the smaller shifted residue is below 97−d. Every shifted residue appears once. For d≥97 no phase ties. The same count applies at a min or a max node: rounding preserves the comparison direction. Thus intersection over the 97 phase tie sets recovers precisely the calibrated tight choices, while the union also includes every child with a scaled deficit below 97. For nested expressions this assertion is per node; counting simultaneous ties along an entire branch needs the common phase rather than multiplying counts.
