# All fault budgets for distinct same-graph sums on the ternary pencil fixture

This completes the finite coding problem in [Shannon's sums-only prism](https://github.com/eliottcassidy2000/math/blob/18aacfb28c80fc7fe553365a93109eaa6689ec22/research/project11_ternary_pencil_same_named_graph_sparse_optimal_prism.md). Keep the same labeled 96 graph–graph meetings or all 120 noncore meetings, with two independent scalar digits per meeting. Each fixed query is a **distinct** sum of two digits in *different* meetings sharing a named graph line (sharing only a pencil line is forbidden). No same-meeting pair, difference read, or relabeling is allowed.

Write d for the required minimum Hamming distance; any e wrong replies and s erasures are uniquely correctable iff 2e+s<d. The exact minima are:

| Required distance | 96 meetings | All 120 meetings |
|---:|---:|---:|
| 1 | 192 | 240 |
| 2 | 193 | 241 |
| 3 | 288 | 360 |
| 4 | 384 | 480 |
| 5 | 480 | 600 |
| 6 | 576 | 720 |
| 7 | 672 | impossible |
| 8 | 768 | impossible |
| ≥9 | impossible | impossible |

These are all distinct-query budgets for the specified fixtures and modes, not a simultaneous lift of all pencils in a new chart.

## Exact lower bounds and sufficient graph certificates

A sum graph has one vertex per digit and one edge per read. Over F₃, the erased bank has a nontrivial homogeneous kernel iff some remaining component is bipartite, including an isolated vertex: a component gives alternating signs and an odd cycle forces zero. Thus minimum distance d is equivalent to tolerating any d−1 whole-read deletions. A vertex's degree is the Hamming weight of its singleton input, forcing minimum degree at least d and giving at least dN/2 reads on N digits. The minimum available number of neighboring meetings is four in the 96 chart and three in the full chart, so maximum feasible distances cannot exceed eight and six.

For d=2, equality N would force all vertices to have degree two, giving cycles. Breaking one cycle with one deletion makes its path component bipartite, contradiction. Thus N+1 is necessary. For d=1 the rank bound is N.

For d≥3 a useful sufficient certificate is a graph of edge connectivity at least d with d edge-disjoint odd cycles. The cuts make the surviving graph connected and the cycles leave at least one odd cycle after d−1 deletions. Our certificates for d≥3 are d-regular, so the same singleton argument proves optimality. The construction uses only the named meeting adjacency; it need not make different nearby clock charts share a mark.

## Low and middle distances

- **d=2:** traverse both printed meeting rails in order, starting at the second of two adjacent triple blocks (positions 21 and 9 respectively). Join the end of the first rail to the start of the second. Close each end's three vertices into a triangle using the corresponding named triple block. The result is an odd barbell on every digit. Cutting a connector leaves an odd cycle on both sides; deleting a triangle edge leaves a connected graph with the other odd cycle. This costs N+1. Delete one read for d=1.
- **d=3:** use Shannon's existing pairs/triples cross-matching; it already has the required three odd cycles.
- **Intermediate regular rails:** retain the two cyclic rails, attach a bipartite cross factor of degree k, and in the one d=7 construction add one disjoint matching within each rail. Prescribe two cross edges in each of d named three-meeting blocks: from top i and top i+1 to bottom i+2. These make d disjoint triangles with the corresponding rail edges. A bipartite capacity matching gives the missing cross edges. All replayed cuts meet the target d; the released edge lists are sufficient for checking this without a factor solver.

## Maximum distance via meeting factors

For the full chart take a bridgeless spanning **3-factor of meetings**, with two edge-disjoint meeting triangles. For the 96 chart use a bridgeless **4-factor** also containing two such triangles. The attached certificates specify the factors on the original printed meeting order. One way to find them is the standard port reduction to perfect matching: one port at each end of each eligible edge, join the counterpart ports, and at a meeting of degree a attach a−k dummy vertices to its ports for a k-factor. Matching counterpart ports selects an edge. The prescribed triangles are forced by forbidding dummy incidence at their selected ports. The correctness of the released certificate does not depend on the search algorithm.

Replace each meeting vertex by its two digits and every selected meeting edge by the four edges of K₂,₂. This gives duplicate-free degree 2k. If a cut splits a meeting, that meeting already supplies two crossing reads per neighbor, hence ≥2k crossings. Otherwise the cut is a cut in the meeting factor multiplied by four; bridgelessness gives at least eight. Each selected meeting triangle lifts to four edge-disjoint digit triangles: choose digit labels (x,y,x XOR y) for the four assignments of x,y. Two meeting triangles give eight edge-disjoint digit triangles. Thus the blow-ups reach the absolute degree ceilings six and eight, with the same locality and sums-only restriction.

The replay checks the entire fixed edge list against the published meeting labels, exact minimum cuts by contraction, and the necessary disjoint odd cycles. In particular it independently checks the full 120-meeting degree-six construction, which does not arise by adding one more cross edge to every vertex of the earlier prism.

## Three independent archive comparisons

- [Signed-cactus barbell witness](https://github.com/eliottcassidy2000/math/blob/6343734e5b818dfa3592ca45c5c218d061f16f2e/05-knowledge/results/heraclitus_erdos151_frozen_cactus_minimal_barbell_witnesses_20261212.md): two odd cycles joined by a path are a minimal witness in a different exact implication model. Here they are the minimum one-erasure protection.
- [Cubic-frame Tutte barriers](https://github.com/eliottcassidy2000/math/blob/13e09d2139b4545eaf11013c62bf1cf6c6637a2c/research/erdos600_cubic_sharp_claws_tutte_barrier_localization_20261214.md): move to the matching graph to see a constrained subgraph; here the vertex ports encode exact regularity rather than degree margins.
- [Simple-collision graph blowups](https://github.com/eliottcassidy2000/math/blob/bfe4ae654cd77d9f4e783084816f247e8a2ba0f9/01-canon/theorems/THM-3972-simple-collision-affine-p-graph-blowup-normalization.md): the archive distinguishes geometric blowup from identifying points. The finite graph blow-up here explicitly preserves the four pair labels, which is what gives the odd-cycle packing.
