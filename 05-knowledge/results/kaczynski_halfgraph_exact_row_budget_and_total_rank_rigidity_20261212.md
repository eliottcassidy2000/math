# Exact half-graph rigidity for every row profile and every total budget

[Shannon's staircase bound](./shannon_erdos592_ultrafilter_wing_halfgraph_exact_rigidity_20261212.md) gives the exact rank after at most d edits in each row. In fact there is an exact answer for **arbitrary row budgets** and therefore ordinary total matrix rigidity, over every field and even allowing nonbinary replacement entries. The surprising part is that arbitrary low-rank approximations cannot beat choosing original staircase rows as centers.

Let H be the n×n staircase H_ij=1 if i≤j. For each row i allow at most d_i entries to change. Put I_i=[i−d_i,i+d_i] on the integer line, and discard the intervals containing n+1. The exact minimum achievable rank is:

    maximum number of pairwise disjoint remaining intervals
      = minimum number of integer points stabbing all remaining intervals.

The outside center n+1 represents the zero row. Points outside [1,n] in a stabbing set may be moved to its nearest boundary, since each nonempty I_i contains its center i∈[1,n].

## Why the interval criterion is necessary and sufficient

**Necessity.** Choose pairwise disjoint surviving intervals in increasing row order. For any nonzero linear combination of the corresponding edited rows, discard the rows with zero coefficient, leaving indices i_1<...<i_s and nonzero coefficients. In the same combination of the original rows, the value is a constant partial sum on each run of integer positions i_j through i_(j+1)−1, and on the final run i_s through n. A nonzero coefficient is a jump, so each selected row index touches at least one run with a nonzero value (the first touches its following run). Assign that row's edit budget to one such neighboring run. Each interior run touches at most its two endpoint indices, and its length i_(j+1)−i_j exceeds d_(i_j)+d_(i_(j+1)) by interval disjointness. The final run has length n−i_s+1>d_(i_s), since its interval does not contain n+1. Thus the original combination is nonzero on **strictly more** than the sum of all participating row budgets. Edits cannot erase it, proving independence.

**Sufficiency.** Pairwise-disjoint packing and point stabbing are equal for intervals, by greedily taking the earliest ending interval and stabbing its right endpoint. For each row choose a stabbing point it contains, or n+1 if available, and replace it with the original step row at that center. Its Hamming distance from the original row is exactly the distance to the center, hence at most d_i. The ordinary centers bound the rank, and n+1 costs no rank because it is zero. This realizes the lower bound without using any nonbinary replacement.

## Closed total rigidity formula

For target rank r between 0 and n, divide

    n−r = (2r+1) q + s,    0≤s<2r+1.

The minimum **total** edits to reach rank at most r is exactly

    (2r+1) q(q+1)/2 + s(q+1).

Indeed the interval result says the total cost is exactly the one-dimensional sum of distances to r centers, with the additional fixed center n+1. Assign each row to a nearest center; cells along the line are contiguous (break ties by choosing the preceding center). A free block of length a costs floor(a²/4) using a median. The final block of length t assigned to n+1 costs t(t+1)/2. Conversely any partition into these blocks and their medians attains that cost or less by assigning to nearest centers. The marginal cost of increasing a free block is 0,1,1,2,2,...; that of increasing the final block is 1,2,3,... . Across all r+1 blocks the cheapest n marginal entries are r zeroes followed by 2r+1 copies of each positive integer. Taking them gives the formula, and each block can take its initial segment of that sorted list.

This also handles a simultaneous per-row **and** per-column cap d: a target rank r is feasible just when n≤r(2d+1)+d. The minimal total itself does not increase whenever it is feasible. Truncate each free block at 2d+1 and the final block at d; the sorted marginal lists still include all levels through d (besides the initial zeroes) and can fill the requested n. Replacing by block medians costs at most d in every row, and a column is changed only in its own block, on at most one side of the median, by at most d rows. Columns in the zeroed final block have at most d edits as well.

Thus an n-point wing with an exact half-graph has a sharp rigidity curve, not just a uniform-row consequence. For fixed r the edit cost is asymptotic to n²/[2(2r+1)], and for r large with r=o(n) it is asymptotic to n²/(4r). It is not yet shown that the actual Darby wing has a half-graph, and this does not settle Erdős #592.

Archive routes: [the interval gaps in the integral CRT frame](./kaczynski_integral_crt_height_gaps_unit_twists_225_20261212.md) suggest replacing an aggregate rank test by a named gap; [the split Hamilton bank](./kaczynski_zeckendorf_55_34_optimal_joint_mask_overlay_1008_20261212.md) distinguishes a physical compatibility certificate from dimension alone; [the ramified Pisano seam](./absolute_pisano_ramified_phase_20261209/README.md) motivates keeping the precise rank repair rather than its numerical total. Here the shape of the actual rows forces interval duality.
