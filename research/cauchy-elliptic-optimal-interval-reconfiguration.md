# Optimal elliptic interval words: exact move distance versus arc distance

[Kaczynski's pairwise arc geometry](https://github.com/eliottcassidy2000/math/blob/7330e544adb53c81c18d47bf2e7ff004198156d8/research/elliptic-level11-optimal-orientation-pair-distance.md) gives Hamming distance between two equal-price orientations. Staying optimal after **each** local move is a different question. In the twenty-cycle interval factor of the marked 11.a1 model, let each move flip a single register bit and require the resulting marked interval to have length 9, 10, or 11. Freeze the other factors. The units here are register flips; in Kaczynski's normalized physical arc units multiply by 3.

Write the interval as (s,l), starting at s mod 20 with length l. Its optimal-path distance to (s',l') is
\[
\min_{j\in\mathbb Z}\bigl(|s'-s+20j|+|s'+l'-s-l+20j|\bigr).
\]
It equals Hamming distance except for opposite length-9 pairs and opposite length-11 pairs. Those have Hamming distance 18 and optimal-path distance 20. There are 40 such ordered pairs out of 3,600, and each has exactly 1,024 shortest move scripts. After identifying global reversal **on this interval factor**, shortest path and folded Hamming distance agree for every pair, and the folded diameter is 10. This last statement is not a claim about a global reversal quotient when other factors are held at specified representatives.

## Endpoint lift and the exceptional pairs

Lift endpoints to (s,s+l) in the integer strip 9≤end−start≤11. Any legal move moves exactly one endpoint by one. A path in the cycle graph therefore lifts to a path in that strip and has length at least the displayed Manhattan distance for its lift. Conversely one may perform the required unit moves without cancelling moves: if the endpoints are both moving in the same direction, interleave them whenever the next move would hit the strip boundary; if they move in opposite directions, the width changes monotonically between allowed widths. This attains the minimum.

If the intervals intersect and do not cover the circle, cut at an uncovered location and lift them to intersecting linear intervals. Their Manhattan distance is exactly the symmetric difference. For a disjoint pair, the Manhattan distance exceeds total length by twice the smaller intervening gap. Both gaps are positive only if both lengths are 9 and the two gaps are one each. If the intervals cover the circle, apply complementation to both and use the disjoint case. These are exactly the two exceptional types. For each length and starting point there is one opposite start. For a length-9 opposite pair, both endpoints move ten steps in the same direction, with two choices of direction. The width increments form a walk of length twenty from state 0 back to 0 in the strip {0,1,2}; pairing consecutive steps gives 2^9 possibilities per direction. Complements give the same count for length 11.

Complementation is an isometry of the move graph, so a quotient distance is the minimum over the two lifts of the destination. In each exceptional case the other lift has Hamming distance two, realized without detour. In all nonexceptional cases a lift of least Hamming cost cannot be exceptional, since least cost is at most ten. A distance-ten pair exists by shifting a length-ten interval by five.

This is the exact distinction between an endpoint test and a legal sequence of changes. The [tiling-slide and graceful register atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tiling-slides-golden-memory-square-sum-graceful-registers.md) suggests preserving the continuing state rather than just the edited-cell count; here the continuing state is the strip of allowed lengths. None of this asserts a rank formula for the elliptic curve.
