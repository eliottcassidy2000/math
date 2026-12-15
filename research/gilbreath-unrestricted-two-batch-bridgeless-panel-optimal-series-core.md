# Optimal bridgeless first panels via cubic cores

There are N≥4 unknown vertex bits up to simultaneous complement, and one lie. In the first parallel batch use a connected bridgeless graph with N+s comparison edges; the final batch may use any vertex pair. For 1≤s≤floor(N/2), the exact smallest possible largest series class is

    L(N,s) = ceil((N+s)/(3s)).

For s=0 it is N. Here a series class consists of edges e,f with e=f or {e,f} an edge cut. By the [series-class syndrome theorem](https://github.com/eliottcassidy2000/math/blob/c78c32edb016fa79bc4e4805bccc2a8f3eea0e74/research/gilbreath-first-panel-series-class-exact-one-lie-branches.md), this translates into exact worst-case total cost N+s+ceil(L/2) when L≥2, and N+s when L=1. Queries in the first batch can be distinct.

## Lower bound

Suppress all degree-two vertices of the initial graph to obtain a multigraph (allowing loops and parallel edges). Since s>0, there is at least one nonsuppressed vertex. Let v and m be the core vertex and edge counts. Suppression preserves m−v=s, and every core degree is at least three, counting each loop twice. Thus v≤2s and m≤3s. Every edge of the original graph belongs to one core chain, and edges of any single chain belong to a common series class: cutting two chain edges disconnects the internal segment. The largest chain has at least ceil((N+s)/(3s)) edges. The argument also applies if repeated first comparisons form parallel edges.

## Attainment

Take a cubic graph on 2s vertices, with edge connectivity three: the triple edge for s=1, K4 for s=2, and the s-prism for s≥3. The prism is 3-edge-connected: if a cut splits both layer cycles, it cuts at least four cycle edges; if it splits just one and leaves the other whole, it cuts at least two cycle edges and one rung; if it splits neither, it separates the two layers and cuts all s rungs. Subdivide the 3s core edges until chain lengths sum to N+s, with all lengths differing by at most one. This gives exactly N vertices. For s=1 and N≥4 at most one of the three chains has length 1, making the subdivided graph simple. In a 3-edge-connected core no cut with two edges can pair different chains: if all core vertices stay on one side, any chain with vertices on the other side contributes two crossing edges; if core vertices occur on both sides, three different core chains must cross. Hence the series classes are exactly the core chains.

## Optimizing the first-panel size

For N>2s the total equals

    N + s + ceil((N+s)/(6s)).

Choosing s near sqrt(N/6) gives **N+sqrt(2N/3)+O(1)**. For the matching lower asymptotic in all connected bridgeless first panels, use s+N/(6s)≥sqrt(2N/3) when 0<s<N/2. The cases s=0 and s≥N/2 already pay at least N/2 overhead. Thus the leading square-root constant is exact in this model. For example N=512, s=9 gives total 531, and no admissible s does better.

The core calculation separates the first-panel design from fault diagnosis: the clock is the length along one subdivided edge, not the order of all N sites. Three-edge-connected cubic cores give the best possible number of such clocks per surplus first read. The unrestricted pair construction is not an aligned-dyadic construction and does not imply anything about the arithmetic origin of the parity bits.
