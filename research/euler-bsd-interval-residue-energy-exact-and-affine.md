# Consecutive labels remove the three-chart obstruction, even with an affine weight

[The residue-tree gluing result](https://github.com/eliottcassidy2000/math/blob/c98b6dd338a59878760f19682743cd0d457abd3d/research/shannon-bsd-residue-tree-greedy-two-chart-flow-three-chart-matching.md) shows that three arbitrary prime charts can encode hypergraph matching. That transition does **not** persist for the full consecutive label bank with constant or affine weights: one contiguous block minimizes every prime-power collision term simultaneously, at any number of primes.

Let S consist of k distinct integers. For any modulus m≥2 put k=um+r, 0≤r<m, and write c_j=|S∩(j mod m)|. With P(x)=x(x−1)/2 for integer x, including negative x, one has the exact defect identity

    sum_j P(c_j) = m P(u)+r u + sum_j P(c_j−u).

This is just binomial expansion and sum_j(c_j−u)=r. The defect is nonnegative and vanishes iff every c_j is u or u+1. It is an exact penalty per marked residue, not merely a bound on a total count. For example, a shallow overfill by two or underfill by one both cost one unit there, and more extreme offsets pay quadratically.

Now sum over m=p^d, d≥1, for each of any number of primes with nonnegative weights (which may differ by depth). This prices the entire valuation energy since a pair contributes once at every p^d dividing its difference. Every block of k consecutive labels is balanced at **every** modulus, so it attains all the lower bounds simultaneously. In a full interval of admissible labels, an affine leaf weight w_x=Ax+B is also minimized by a consecutive block: use the leftmost k if A≥0 and the rightmost k if A≤0. These are exact nested optima simultaneously for all k in those models. If the interval has some named holes, the same identity still supplies the exact surplus over the unattainable or attainable balanced lower bounds. It does not presume that a survivor set after sieving has any given occupancy.

There is also a reduction for non-affine costs in the collision-free regime. Let p_min be the smallest active prime. For k≤p_min, a complete consecutive block gives zero energy, so the joint zero-cost question is automatic on the full interval regardless of the number of charts. For k>p_min no set of k labels has zero energy if depth one at p_min has positive weight. The arbitrary-input hardness reduction therefore genuinely needs the sparse set of admissible labels or additional weight constraints; it is not evidence of hardness for the ordinary jet interval.

Connection to prior work: the residue classes form named rows of the old divisor board. The two terms separate the balanced staircase forecast from its exact signed occupancy defect. For a window in Gilbreath work one can use the defect for an explicit set of candidate integers, but a complete interval is not a genuine consecutive-prime set. For ordinary BSD jets the actual factorial leaf weights can be non-affine, so the general weighted interval problem and the manuscript's arithmetic transfer are not solved by this argument.

Verified the per-modulus identity for all subsets of intervals of lengths 1 through 13, with moduli 2 through n+1 (196,610 checks).
