# The exact adaptive one-lie budget for arbitrary finite-group reports

Let c coordinates carry labels in a nontrivial finite group G, modulo simultaneous left multiplication. A grouped report on up to r coordinates gives their relative labels up to the same gauge, and one entire report may be corrupted. For 3<=r<=c, the exact adaptive budget is
\[
\left\lceil\frac{2c}{r}\right\rceil+1.
\]
This extends the binary all-width construction and Kaczynski's finite-group triple case to every width, including noncommuting groups such as S_p. It presumes the physical reader gives a complete local orbit, not that an arbitrary polynomial coefficient has done so.

The lower bound follows along a truthful transcript. If a coordinate has been queried fewer than twice by the penultimate reply, changing it leaves an alternative with at most one lie expended. Its truthful final answer can also be given by the truthful state spending its one lie. Thus at least 2c incidences are needed before the last possible reply.

## Four or more initial reports

Put c coordinates on the edges of a loopless multigraph with m=ceil(2c/r) vertices, max degree r, and 3-vertex-connected underlying graph. Query each vertex star. If one declares report u bad, all other reports determine at most one candidate global state: connect their gauges through the connected graph with u removed, then recover every edge from a good endpoint.

Any two candidate truths with declared bad vertices u,v agree after one common gauge everywhere outside the bundle uv. Indeed all reports outside u,v are simultaneously good for the two candidates, and their subgraph remains connected. Three candidate truths would yield differences restricted pairwise to the three disjoint bundles uv, uw, vw. Align all three at an edge incident to a vertex outside the three suspect vertices. This edge is a common gauge reference for every pair. Ordinary transitivity of equality, with no commutativity needed, now forces each of the three differences to vanish, contradiction. Thus there are at most two candidates, and an anchored pair separates them. If the transcript is compatible with zero lies, it already determines the truth because a single changed report cannot change a state when all other stars have connected union and cover every coordinate. When a diagnostic is needed the sole corruption is therefore already spent.

For r>=4 the required report graph exists. For even m>=4 start with the even cycle plus antipodal matching. Removing two vertices either leaves one path or two runs. In the latter case the left endpoint of the shorter run has antipode in the other run: the shorter length is at most m/2-1, and the antipode is neither removed boundary. This proves 3-vertex-connectivity. For odd m>=5 start with the even core on m-1 vertices, subdivide an edge, and join the new vertex to any third old vertex. If the new vertex is deleted, deleting at most one other vertex leaves a 2-vertex-connected old graph before removal of one edge, hence connected afterward. If the new vertex remains, a surviving old path across the subdivided edge can use it, and at least one of its three neighbors remains. This verifies 3-vertex-connectivity directly.

The core has 3m/2 edges for even m and (3m+1)/2 for odd m, at most c since c>r(m-1)/2. Spare degrees are equal except for a possible deficit of one at the old vertex joined to the subdivision. The largest spare degree is at most the sum of the others plus one. Pair spare stubs at distinct vertices until using c edges (one can repeatedly choose two largest remaining piles, which preserves this inequality). Parallel edges do not change vertex connectivity. For r=3 the cubic core/subdivision construction and its finite-group decoder were proved separately.

## Two and three initial reports

If m=2 then c=r in the stated range; three repeated full-group reads are optimal.

If m=3, take two r-sets A,B covering all coordinates, with shared nonempty intersection. If the replies disagree on the overlap, the corruption has occurred: repeat A and B, for at most four reports. Otherwise align their shared gauges, yielding one provisional state. Read just the symmetric difference, of size 2(c-r)<=r. If that agrees with the provisional state the answer is determined. If it does not agree then the lie is spent, and there are at most three candidates: the provisional state (third report bad) or one correction on each of the private sides (one of the first two reports bad). In the latter cases the opposite unchanged private side fixes the gauge of the third reply, determining the other private side. The overlap is unchanged. One last report containing a shared anchor and one changed coordinate per surviving correction separates the candidates; its size is at most three. These arguments use only equality and a free common group action, not coordinatewise multiplication of the reports.
