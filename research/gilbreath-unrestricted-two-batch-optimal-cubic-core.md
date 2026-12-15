# The optimal unrestricted two-batch comparison panel has a cubic core

Build on the [series-class description of one-lie branches](https://github.com/eliottcassidy2000/math/blob/c78c32edb016fa79bc4e4805bccc2a8f3eea0e74/research/gilbreath-first-panel-series-class-exact-one-lie-branches.md) and compare the [literal staggered Gilbreath audits](https://github.com/eliottcassidy2000/math/blob/f98030b3a72f6f6448618dd436d858e08b6d20b4/research/weil-gilbreath-two-batch-one-lie-square-root-overhead.md). Recover N unknown binary signs up to global complement with one bad comparison. Require a connected bridgeless first panel, so that a clean transcript needs no repair. Here **any pair of sites** may be compared; literal dyadic comparisons are a restriction of this model, not the source of the upper construction.

For even N≥4 let the first panel have N+s reads. A cycle (s=0) has worst total N+ceil(N/2). For 1≤s<N/2 the exact optimum is
```
N + s + ceil((N+s)/(6s)).
```
At s=N/2 the exact optimum is 3N/2, with no follow-up. Larger first panels cannot improve the global minimum. Optimizing over s gives N+sqrt(2N/3)+O(1), achieved by choosing s within O(1) of sqrt(N/6) for large N. For example N=512 needs exactly **531** under these rules (take s=9). The formula is also a lower bound for dyadic first panels and repairs that meet these assumptions. The difference from the adjacent-path lower bound is that the first panel here does not have to include that path.

## Series chains can be spread over at most 3s ports

In a connected bridgeless graph, every vertex has degree at least two. If not all are degree two, suppress the degree-two vertices into maximal chains. The resulting connected multigraph (allow loops) has n_core vertices of degree at least three and e_core−n_core=s, since subdivision changes edges and vertices by the same amount. Thus n_core≤2s and e_core≤3s. Every chain is wholly in one series class: deleting any two of its edges disconnects the intermediate vertices. The original graph has N+s edges, so the largest series class has at least ceil((N+s)/(3s)) edges. This also applies to panels with repeated comparisons, interpreted as parallel edges.

## A balanced subdivision attains the bound

Take a cubic 3-edge-connected core with 2s vertices and 3s edges. For s=1 take three parallel edges joining two sites; for s=2 take K4; for s≥3 use the prism C_s square K2. The prism is 3-edge-connected: a cut splitting both layers crosses at least four cycle edges, one split layer contributes two cycle edges and at least one matching edge, and a cut separating the layers crosses all s matchings.

Subdivide the core edges into chains of lengths differing by at most one, with total length N+s. This gives exactly N vertices and can be chosen simple (for s=1 and N≥4 at most one chain has length one). Because the core has no 2-edge cut, no two chains merge into one series class: deleting at most one edge of each of two different chains still leaves the core connected, and each broken chain's pieces attach to that core. Hence the largest class is exactly ceil((N+s)/(3s)). By the series-class lemma a bad transcript leaves the lie already spent and a cyclic list of t possible locations. With arbitrary comparison pairs one parallel repair takes exactly ceil(t/2) comparisons for t≥2 (each comparison makes at most two signature changes and half-windows attain the bound), and zero for t=1. Substitute the largest class to obtain the formula. For s=N/2 no subdivision is needed and no bad transcript is ambiguous.

The arithmetic problem is different: a valid dyadic construction would have to realize both the weighted subdivision lengths and the follow-up chords at allowed physical strides. The cubic-core count prices what such a construction has to achieve. It does not supply a prime mismatch or integer gap data.
