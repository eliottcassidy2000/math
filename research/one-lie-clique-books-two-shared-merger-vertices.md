# Exact one-lie budgets for clique pages sharing two vertices

The [articulation-tree law](https://github.com/eliottcassidy2000/abstract-structures/blob/3965d5568d3fddbc349e45c4988e59e1441c85b4/concepts/cut-codes/one-lie-articulation-gluing-shared-merger-bands.md) links banks at one shared vertex. Here all pages share **two** marked vertices u,v and the edge uv, so the link is not an articulation. Page i consists of u,v and a private clique of size a_i≥2, with all its edges to u and v. There are k≥2 pages; private sets are disjoint and have no edges to each other. The shared edge uv is one physical edge, not a duplicated read. Each edge reveals XOR of its unknown endpoint bits, read at most once with at most one erroneous report. Decide whether the vertex labeling is constant.

Set (A=\sum_i a_i), (B=A+k), and (t_i=4) for even (a_i), (t_i=3) for odd (a_i). Then
```
adaptive optimum:   B+2 for k=2;   B+1 for k≥3.
fixed optimum:      (3A+Σt_i)/2, except add 1 for k=2 and both private sizes odd.
```
For two pages the fixed formula is equivalently `floor(3n/2)+1`, where n=A+2. This is a linked physical-read model, not a construction of a literal Collatz table or a proof of descent.

## Adaptive proof

On an all-zero prefix the queried subgraph must span and every cut must have at least two edges. In page i, each private vertex then has degree at least two, and the private set has at least two edges to u,v. Summing degrees shows at least (a_i+1) distinct queried edges incident to the page's private set. These sets of edges are disjoint, so the all-zero cost is at least B. When that branch first becomes safe, some cut has just moved from size one to size two, containing the last edge. Flip the last reply: both the constant word and that cut are still possible, requiring at least one more read. For k=2, n=B, so the [universal vertex-floor argument](https://github.com/eliottcassidy2000/abstract-structures/blob/47bb6e32f20a7c071e23ad1d26df6599f54e95bd/concepts/cut-codes/one-lie-shared-edge-vertex-budget-and-hamilton-cycle-criterion.md) strengthens this to B+2.

For an upper bound choose a private Hamilton path in each page. Read all k private paths **before** the two ports of each path, the first to u and the last to v. These B edges are the union of k internally disjoint u−v paths; their all-zero transcript certifies constancy. After a first report of one, a second one rejects immediately. Otherwise finish the following singleton-one diagnostic, which only needs a connected queried graph in which the reported edge lies in no cut of size at most two.

* If the first one is on an internal private edge xy, finish the private paths, read the four edges from x,y to u,v, and attach every other page at just one port. The two alternate x−y paths through u and through v are edge disjoint. The graph is connected, and the total is ((A-k)+4+(k-1)=A+3\le B+1).
* If the first one is a port (u x) (the other case is symmetric), finish the B scheduled edges and add (v x). For k≥3, the other pages supply two edge-disjoint u−v routes, and this page supplies two edge-disjoint v−x routes: the new edge and the private path exiting at v. Pair them to protect (u x). Exactly B+1 queries suffice. For k=2, query uv as the second extra edge to supply the missing u−v route, giving B+2.

The order does the work: every risky internal edge is tested before the schedule has paid to close the other pages. In particular small K4 pages do not force a late internal-edge surcharge.

## Fixed proof

A fixed set of reads works exactly when the sampled graph has cut size at least three: the zero word and a cut of size at most two have intersecting radius-one Hamming balls. In page i let (d_i) be the total degree excess over three of its private vertices, and (c_i) its cut degree to the two shared vertices. Both (d_i\ge0) and (c_i\ge3), with (d_i+c_i\equiv a_i\bmod2). Thus page i uses at least ((3a_i+t_i)/2) edges, not counting uv.

To attain the bound, for each page first use a local graph where the two shared vertices are fused to one virtual vertex.

* Odd (a_i): use the cubic 3-edge-connected cycle-plus-antipodal-matching graph on (a_i+1) vertices. The virtual vertex has three ports; split these (2+1) between u and v in either orientation. The private graph after removing the virtual vertex is connected (two components would each need at least three of its three ports). So any cut separating u,v contributes at least one edge on this page. For a cut not separating u,v the original local 3-edge connectivity is unchanged.
* Even (a_i\ge4): on the private set use a cycle and the antipodal matching, but replace two matching edges by the four ports from their endpoints to the virtual vertex. Fusing the ports gives a 3-edge-connected graph: for a cut not containing the virtual vertex, every lost crossing matching edge supplies a replacement port crossing. When splitting the ports (2+2), an arbitrary cut separating u,v contributes at least two edges. If the private cycle is split, it has two crossing cycle edges; otherwise the opposite shared vertex has two crossing ports.
* Even (a_i=2): keep the private edge and all four ports. The two-port-per-shared-vertex contribution is at least two for a cut separating u,v, and fusing them gives all necessary cuts of size at least three.

The cycle with its antipodal matching is 3-edge-connected: a cut with only two cycle edges is a contiguous interval, and its shorter shore has a matching edge outside it. For the assembled graph nonseparating cuts use a local certificate as above. Separating cuts have at least three edges whenever k≥3, or k=2 with an even private size. If k=2 with both private sizes odd, add the one physical edge uv; this makes every such cut have size at least three.

That last extra edge is forced by equality in the lower bound. Equality would require all private vertices cubic, exactly three ports per page and no uv; the two shared vertices would also have degree exactly three. The 2×2 matrix of port counts, indexed by page and shared vertex, then has all row and column sums three. Assign each page's private vertices to the side of the shared vertex receiving more of its ports. The resulting u−v cut has at most one crossing per page, so at most two overall. This contradicts 3-edge connectivity.
