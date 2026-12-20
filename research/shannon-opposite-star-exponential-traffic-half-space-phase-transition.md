# The asynchronous opposite-star clock has a half-space transition

The [opposite-star geodesic interval](https://github.com/eliottcassidy2000/math/blob/d14e45da745e87322391d745354f4b0baf2dfce7/research/gauss-opposite-star-geodesics-shifted-staircase.md) is the ideal lattice of the shifted staircase 1≤i≤j≤m. Its diagonal cells are bridge replacements; its other cells cross priorities. The [deterministic parallel schedule](https://github.com/eliottcassidy2000/math/blob/38e3bafbaa54b9a2b8c4e998ba4120166e0bb82d/research/lagrange-opposite-star-geodesics-rule184-traffic-clock.md) takes 2m−1 ticks. Here is a different, asynchronous schedule with an exact fluctuation transition.

When a move becomes enabled, start its own independent exponential waiting time, with rate α for replacements and 1 for crossings. Enabled moves remain enabled until performed. If C(i,j) is completion time of cell (i,j) and X(i,j) the attached wait, then
```
C(i,j)=X(i,j)+max(C(i−1,j), C(i,j−1)),
```
omitting nonexistent predecessors. The diagram is the half-quadrant up to (m,m), so the finishing time is exactly the exponential half-space last-passage time H(m,m), sample by sample for the same weights. In the lane picture this is asynchronous rightward exclusion, with entry rate α and a blocked right endpoint; there is no extraction clock.

By [Baik–Barraquand–Corwin–Suidan, Theorem 1.3](https://www.phys.ens.psl.eu/~barraquand/papers/pfaffianschur.pdf#page=6), the terminal time for fixed α has these limits:
- α>1/2: center 4m, scale 2^(4/3)m^(1/3), GSE Tracy–Widom;
- α=1/2: the same center and scale, GOE Tracy–Widom;
- 0<α<1/2: center m/[α(1−α)], scale sqrt(m(1−2α))/[α(1−α)], standard normal.

The transfer is exact because the two predecessor relations coincide, not because two models have matching variances. Slowing replacements past the half-rate threshold changes both the leading clock and the exponent of its fluctuations. The unit deterministic waits reproduce the longest-chain time, not the exponential fluctuation law.

## This does not uniformly sample shortest paths

Even at α=1, the next enabled move is uniform only *among the moves currently available*, not among all completions. At m=4 the twelve shortest paths split as five paths of probability 1/8, five of probability 1/16, and two of probability 1/32. To replay this, start at lane mask 0 and branch over injection if bit 0 is 0, and every hop if the adjacent bits from left to right are 10. Multiply the path denominator by the branch size at each state. At m=3 both paths have probability 1/2; the distinction starts at m=4. The [uniform-state Ferrers clock](https://github.com/eliottcassidy2000/math/blob/699c59957e2895288eed2741d43612fbb555769d/research/euler-opposite-star-uniform-state-staircase-clock.md) is a third measure, not either path law.

This is a stochastic completion clock on an existing abstract tournament-repair interval. It does not concern Rule 30, prime runs, or random draws from all permutation-chart repair trees.
