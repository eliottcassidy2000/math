# Cubic cores give the exact clean-stopping two-batch comparison benchmark

Use the [series-class syndrome law](https://github.com/eliottcassidy2000/math/blob/c78c32edb016fa79bc4e4805bccc2a8f3eea0e74/research/gilbreath-first-panel-series-class-exact-one-lie-branches.md): a connected bridgeless first graph uniquely decodes every valid transcript, and a nonzero syndrome names a single series class. An unrestricted truthful final batch needs zero queries for a singleton class and ceil(t/2) for a class of t≥2 edges, by the cyclic interval signature rule.

In this note vertex comparisons are unrestricted. The first panel must stop on a truthful transcript, so it must be connected (otherwise some relative flips are unrecovered) and bridgeless (a bridge cut is indistinguishable from one lie). We ask when at most N+k total comparisons suffice for N≥3. For each integer k≥3 the exact largest supported order is

    N_max(k) = 6 floor(k/2) ceil(k/2) − floor(k/2).

In particular the overhead of optimal unrestricted clean-stopping two-batch repair is sqrt(2N/3)+O(1), versus the larger coefficient in the [adjacent-path-first dyadic construction](https://github.com/eliottcassidy2000/math/blob/f98030b3a72f6f6448618dd436d858e08b6d20b4/research/weil-gilbreath-two-batch-one-lie-square-root-overhead.md). This is not a construction with prescribed dyadic cells.

## Lower bound from the suppressed core

If the first graph has N edges it is a cycle, and repair needs ceil(N/2). Otherwise let the first graph have N+x edges with x≥1. Suppress chains of degree-two vertices. A chain's edges have one common series class, since every cycle either traverses the chain or avoids it. The connected core may have loops or parallel edges but has minimum degree at least three (counting loops twice). Suppression preserves edges minus vertices, so the core has at most 2x vertices and 3x edges. Thus there are at most 3x series classes for the N+x first reads, including singleton classes. If the repair budget k−x is at least one, every class must have size ≤2(k−x), hence

    N ≤ 6x(k−x)−x.

For k−x=0 only singleton classes are allowed, giving N+x≤3x, or N≤2k. The cycle also gives N≤2k. The integer maximum of 6x(k−x)−x for positive x<k occurs at x=floor(k/2); the result is at least 2k when k≥3.

## Matching construction, including the budget threshold

Choose x=floor(k/2). When N>2k, start from a cubic 3-edge-connected core on 2x vertices: the theta multigraph of three parallel edges for x=1, K4 for x=2, and the circular prism C_x × K2 for x≥3. The prism is 3-edge-connected: a cut varying in both layers meets at least two edges in each; a cut varying in just one layer meets two cycle edges and at least one rung; whole-layer cuts meet all x rungs. Subdivide the 3x core edges into chains with total N+x edges and all lengths at most 2(k−x). This is possible exactly in the specified range; for the theta case chains may all have length at least two, so the first graph can be simple. The new graph's series classes are exactly the subdivision chains: a cut using two edges in distinct chains would give a cut of size at most two in the core if its sides split core vertices, and if all core vertices lie on one side the two-edge cut must bound a segment of a single chain. Its final repair cost is at most k−x. For N≤2k the simple cycle suffices. This proves the exact capacity.

At capacity, each cubic edge has chain length 2 ceil(k/2). No extra first-panel query identifies the lie by itself; the smaller budget comes from producing three separate diagnostic classes per unit of cycle surplus rather than using the same path as a baseline. A useful next design test for Gilbreath is whether literal dyadic comparisons can realize similarly balanced subdivisions of a 3-edge-connected core and also realize enough of the interval tests inside each series class. The cubic benchmark removes the unrestricted information-theoretic uncertainty without assuming either geometric property.
