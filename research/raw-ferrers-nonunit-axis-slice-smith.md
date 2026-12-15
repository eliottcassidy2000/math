# Nonunit Newton axes still split punctured raw Ferrers banks

[Hadamard](https://github.com/eliottcassidy2000/math/blob/552e5230a1e853b44e4a3603e829d475e5b844e4/research/project11-ferrers-integral-two-node-smith.md) removes axes with unit Newton pivots to obtain a direct sum of collision rectangles. [Cauchy](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ee2fc33c82b774347554d1880f609d621b5ae852/sources/project11-greedy-scaled-confluent-ferrers-smith.md) achieves column divisibility by pricing confluent reads. The useful fusion is to invert **only the unit part of the axis**, not its diagonal: good axes may have arbitrarily deep *nonunit* pivots without requiring scaled reads.

Let U and D be finite coordinate downsets of inputs and occurrence-ordered Hasse reads over a DVR. On the i-th axis let N_i(j,e) be the read of the e-th monic Newton polynomial and d_i(e)=N_i(e,e). Say an axis can be normalized if d_i(e) divides N_i(j,e) whenever j≥e; no restriction on the valuation of d_i(e). Fix any set G of such axes. For each common G-index g (i.e. with nonempty input and read slices), define U_g,D_g by fixing those coordinates, and let A_g be the original bank for the remaining axes indexed by U_g,D_g. The complete list of nonzero Smith valuations of the full rectangular raw bank is the union over g of

    { ν + Σ_{i∈G} v(d_i(g_i)) : ν is a Smith valuation of A_g }.

Zero rows and columns can be retained or discarded. This works with multiple arbitrary remaining axes; in the one-axis situation it is a list of exact rectangular Hasse problems, with **every extra available read preserved**.

## Proof

The tensor Newton change of polynomial columns is unimodular on U. On each normalizable axis write N_i = L_i diag(d_i), where L_i is integral lower unitriangular. Act on the read rows by L_i^(-1) along that axis. Only indices at or below the row index occur, so all required rows lie in D even when D is punctured. This operation is unimodular, and operations on distinct axes commute by separability of finite triangular sums. In the transformed matrix each normalizable axis enforces equality of input and read indices and contributes d_i(g_i), with no division by it. Thus obtain the stated direct sum, and multiplying a whole block by a nonzero scalar shifts every Smith valuation by its valuation.

## Raw colliding axes to which this applies

For distinct nodes, order them by the greedy p-ordering rule: at step e choose a still-unused a that minimizes Σ_{k<e}v(a−a_k). A value read at a later node is a product with valuation at least that minimum. This proves normalization for **raw value reads** whether or not all points collide modulo p. The order defines the Ferrers packet; changing a supplied order can change a punctured packet and cannot be done silently. Repeated points are allowed on any axis satisfying the original explicit test, but repeating a point does not automatically preserve it.

## A rectangular overlap really helps

At p=2 take raw nodes x=(0,2,4) in greedy order and y=(0,2,0) with the last read the first derivative at zero. The x axis normalizes with valuation costs (0,1,3). For U of slice lengths (3,2,1) in x and D of lengths (3,3,1), the y blocks are:

- x=0: raw y bank on degrees 0,1,2, with Smith valuations 0,0,2;
- x=1: three raw y reads on degrees 0,1, yielding valuations 0,0 before the common shift 1;
- x=2: one unit, shifted by 3.

The spectrum is (0,0,1,1,2,3). If D is cut back to the square bank U, the x=1 block reads only values at 0,2, so the spectrum is (0,0,1,2,2,3). At precision 4, the extra read gives one additional binary digit even though the fraction-field rank remains six. Its guard at full recovery is still 3: changing the whole Smith list and changing the hardest digit guard are different questions.

The structural basis is the atlas's [Newton baseline](https://github.com/eliottcassidy2000/math/commit/85e6a75bae20cc66c92c557aa67f253d0acc2dcb), [ordered hexagon](https://github.com/eliottcassidy2000/math/commit/1612d4d845f9293f51aba11befd50cae6551d0ab) (actual commuting triangular maps rather than only endpoint costs), and [mixed overlap bit](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3) (keep the rectangular row that a rank-only compression discards). This prices a supplied additive local chart, not the Lean-selected arithmetic frames.
