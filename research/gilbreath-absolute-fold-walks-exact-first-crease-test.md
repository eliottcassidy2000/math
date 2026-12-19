# A first-crease test separates actual folds from nearest-neighbor walks

The [odd-height escape conflict graph](https://github.com/eliottcassidy2000/math/blob/66a4b3b4ed454395a14a76f9ac4386535cfab9e0/research/gilbreath-odd-two-level-conditional-escape-conflict-graph.md) is sharp from distance and parity alone. Here is an exact additional invariant of true compositions of absolute folds. It gives a finite test for all responses on a bounded candidate interval.

Suppose f on the integers 0,…,H is nonnegative and changes by ±1 across every step. It is a composition of maps x↦|x−c| with nonnegative integer creases c if and only if it passes this recursion:

1. A monotone f passes.
2. Otherwise some interior index k must satisfy f(k−j)=f(k+j) for every j with 0≤j≤min(k,H−k). Define g(j)=f(k+j) when k+j≤H and g(j)=f(k−j) otherwise, for 0≤j≤max(k,H−k). At least one such choice of k must give a passing g.

Before the first fold that makes a strict cut in the current image interval, every fold restricts to an affine isometry of that interval. The first strict cut therefore identifies all pairs at equal original distance from one interior k. They can never separate later. Its image is the shorter full integer interval [0,max(k,H−k)], and the remaining composition realizes precisely g. This proves necessity, while prepending |x−k| proves sufficiency recursively. An increasing monotone map x↦x+c is obtained by reflecting in M and then M+c for M≥H; a nonnegative decreasing affine map on this interval is already one reflection. This proves the base case and finite termination.

The first possible failure occurs at H=5. The output (0,1,2,1,2,3) passes the parity and step-size tests but has only two possible centers, its turning points 2 and 3. The distance-two pair at either one has different outputs, so neither center is legal. For H≤4 any turn at 1 or H−1 automatically works (the sole symmetric pair is equal), while the only remaining nonmonotone H=4 case has just its central turn and is symmetric. Induction then supplies realizability through H=4.

This criterion concerns the complete response of a crease chain, not just membership of selected inputs in a two-height target. Consequently the example establishes that the parity-and-distance response model is strictly larger, but does not claim a gap in the optimal escape probability for any particular law. The actual Gilbreath creases are fixed by the earlier prime gaps; allowing arbitrary legal creases is itself a relaxation.
