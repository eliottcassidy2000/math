# The single-port repair radius at a prescribed port count

The [unrestricted local seven-replacement witness](https://github.com/eliottcassidy2000/math/blob/7050c9967a036c2b31ddb1697f59fcde8945c0c9/research/tournament-31-long-clock-gap-and-batch-transport-cutoff.md) does not pin how many incoming ports remain. Fix progression barriers, let their gaps have v_i vertices, H=sum v_i, and prescribe p ports, hence k=(H−p)/2 matched edges. Write K=sum floor(v_i/2), and let o be the number of gaps of odd length. Then the largest possible size-preserving repair from moving one port in gap j is exactly

    min(k, floor((v_j−1)/2))

provided k is a nonnegative integer, k≤K, and, if v_j is even, k<K. If this value is zero, no nontrivial move is possible. The overall radius is the maximum over eligible gaps, or zero if there are none. In particular, at the maximum matching size a port cannot move in any even gap, regardless of how long that gap is. This is strictly more specific than pricing arbitrary deletion counts.

## Proof

A move of cost r must alternate on a subpath of 2r edges and 2r+1 vertices. In each of the old and new matchings, r edges of the matching lie there, and the remaining endpoint of that subpath is the incoming port. Consequently neither matching uses an edge joining this subpath to its exterior. All remaining edges of the matching are shared, since the other gaps and the complements of the arc are unchanged. Thus r≤k and 2r+1≤v_j. If v_j is even, exactly one port on that odd subpath forces at least one additional unmatched vertex in that even gap, so that gap does not have maximum matching size. In particular total k<K.

For sufficiency choose any r between 1 and both bounds. Put the alternating pair of r-edge matchings on the **initial** 2r+1 vertices of a gap. There is only one residual path in that gap, so the still available matching capacity outside the subpath is

    sum_{i≠j} floor(v_i/2) + floor((v_j−2r−1)/2)
      = K−r−1{v_j is even}.

The hypotheses give space for k−r common matching edges outside; every count from zero up to this capacity is attainable by taking a subset of a maximum path matching. Declare unmatched vertices to be ports. The two matchings then have k edges, differ only by exchanging the port at the two endpoints, and replace exactly r edges. This proves attainment at the displayed radius for each gap.

The condition k<K for an even gap is equivalent to p>o in any feasible state, since K=(H−o)/2. Thus the number of ports above the minimum decides whether even gaps can serve as a transport channel at all. This result is local: prescribed endpoints supplied by other clocks still need the original alternating-arc test.
