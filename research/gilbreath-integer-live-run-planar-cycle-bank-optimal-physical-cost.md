# Integer Gilbreath gauge is a planar graphic code: optimal physical read cost

Follow the [integer live-run gauge](https://github.com/eliottcassidy2000/math/blob/e1b630ef55cde0fab37278c07ff76eff9ddd6672/research/gilbreath-all-order-signed-tensor-stabilizer-and-live-run-gauge.md) and [Euler's saturated fixed fault bank](https://github.com/eliottcassidy2000/math/blob/7323e45efe03c69589f6aee797c1fe19bd01fbce/research/euler-gilbreath-saturated-wall-reports-factored-code.md). We distinguish the number of XOR queries from their total physical cost: a query of Hamming weight w costs w sign-coordinate incidences. All statements here concern the independent formal signed fold with known top integer half-gaps (or a modulus where the integer stabilizer is attained). No actual-prime lower bound is claimed.

## 1. Exact graph, not analogy

Take one vertex for each contiguous live run of each row, and an extra ground vertex. Recall a gate is live iff it descends from a nonzero first difference. Every live gate gives an individual edge from the run of its live parent(s) to its own run. First-row gates give edges from ground. Two live parents of one gate are adjacent and hence in one run. Pin each run that contains a named output by identifying its vertex with ground. The apex is always among the outputs considered here. In the all-zero first-difference case the graph has no edges.

Each live gate's invisible translation is exactly the sum of the two endpoint potentials over F2, with ground potential zero. Thus the invisible subspace on live signs is the incidence cut space of this precise multigraph, and its annihilator is its binary cycle space. Dead gates are discarded. Every fixed query in a minimum bank therefore belongs to the cycle space, and any cycle basis is a minimum-query bank.

The edges also have literal locality. Before pinning and removing parallel multiplicities, the run vertices form a rooted tree with apex run as root: every run flows entirely into exactly one run of the next row, and every nonroot has a unique successor. The extra ground has edges to first-row runs. For a leading trace the pinned vertices form one connected path from the first live leftmost run to apex; the conjecture is *not* needed for this geometric fact. Removing ground after pinning therefore leaves a forest. The graph is planar: embed each forest component in a disk with all vertices on the boundary (a tree has an outerplanar embedding), add its ground spokes from outside, and unite all the components at ground. Loops and parallel edges preserve planarity.

Every live edge lies on a ground-to-ground walk with no repeated edge: follow an ancestral live path from the first row and a descendant path to the apex, taking the selected gate edge between them. In the run tree the paths occupy different rows, so each edge occurs only once even after pinning. The closed trail contains a cycle through that edge. Hence there are exactly L live edges and none is a bridge.

## 2. Minimum weight fixed bank: a terminal MST

First remove the loops (each is one independent read of weight 1). In each remaining parallel class retain one representative; all other edges supply one independent 2-cycle each. The compressed graph consists of ground joined to a forest, with one spoke for each attachment. In every tree component let S be the spoke endpoints. Its simple cycles are in bijection with pairs in S; the length of the cycle for x,y is d_T(x,y)+2.

Projection of a cycle to its ground spokes identifies the cycle space of the compressed component with the even-weight binary space on S: for a chosen even set of spokes the tree supplies the unique joining edge chain. A set of paired spokes is a basis exactly when it is a spanning tree on S. Thus the minimum-weight and minimum-bottleneck basis in the compressed component is a minimum spanning tree of the complete graph on S with weights d_T+2.

Write l for loop count, P for parallel excess after removing loops, and W for the summed terminal MST weights. The optimum total physical cost is exactly
  l+2P+W.
To prove lower bound, project any basis to the compressed graph and select an independent subset of images spanning its cycle space. Projection never increases cost; a cycle-space basis there can be split into simple cycles without increasing total cost by linear matroid exchange, since every vector is a disjoint union of simple cycles and they span the vector. Remaining independent basis vectors in the original loop-free graph each cost at least two. Loops give a direct coordinate summand; deleting their coordinates cannot increase cost, and at least l more weight is required to span this summand. The upper bound is the explicit loops, parallel 2-cycles and MST simple cycles. This argument also proves minimal maximum query weight via the same projection and minimum-bottleneck spanning tree.

For an apex alone the unpinned tree has leaves at the first-row live runs, and one terminal at the ground-adjacent child of the apex (or direct parallel collapse when the final two levels are trivial). More generally the tree metric algorithm handles all endpoint degeneracies. The wall pins one whole run path, explaining the much smaller costs of the joint bank.

## 3. One erasure has an exact simultaneous optimum

Let r be the exact integer fixed-query rank and L the number of live gates. At least r+1 binary queries are necessary to survive any one erasure (unless r=0). Moreover every live sign coordinate must occur in at least two query supports: its unit vector is not invisible, since its graph edge is not a bridge, so a surviving bank cannot have a column of weight one or zero. Thus total physical cost is at least 2L, regardless of the number of queries.

Attain both bounds at once. Use a planar embedding and query every face-boundary cycle vector, including the exterior face. By Euler's formula and the standard face basis of the binary cycle space, there are r+1 faces, their vectors span rank r, the only dependency is their total XOR zero, and every nonbridge edge is incident to two distinct faces and occurs exactly twice. This is the binary face relation (Mac Lane's planar 2-basis mechanism). Deleting any face leaves a basis. Therefore the physical optimum for one erasure is *exactly 2L*, simultaneously with minimum query count r+1. No separate error-correcting construction is needed for this case.

More generally, repeating this face bank d/2 times for even minimum distance d gives an exact minimum physical cost dL, since the even-weight face code has distance two. This may not minimize query count for d>2. For d=1 use the previous MST formula. If d is odd, the same lower bound dL holds; adding a no-fault optimal bank to (d−1)/2 copies of the face bank gives an explicit upper bound (d−1)L + l+2P+W. The gap is an exact physical-code target, not a conjecture about primes.

## 4. Exact tests on initial actual prime half-gap seeds

Using N+1 consecutive half-gaps starting at 3, the graph algorithm gives the following exact costs and ranks with independent signs. The full-wall columns are the complete leading trace.

| N | live gates | apex rank | apex physical cost | largest apex read | wall rank | wall physical cost | largest wall read | one-erasure physical cost |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|4|9|6|14|4|8|13|2|18|
|8|35|28|62|8|34|47|2|70|
|12|77|66|142|12|76|97|2|154|
|16|134|118|252|16|132|159|2|268|
|24|298|274|572|24|296|339|2|596|
|32|526|494|1020|32|524|583|2|1052|
|64|2072|2003|4080|64|2065|2188|3|4144|
|94|4456|4356|8818|94|4448|4660|3|8912|
|128|8242|8104|16356|128|8230|8539|3|16484|
|256|32874|32599|65492|256|32853|33538|3|65748|
|1024|524733|523651|1048442|1024|524673|527611|3|1049466|

For depth94 specifically the apex bank is 4349 pairs and seven longer cycles of lengths 4,4,4,4,4,6,94. The joint wall instead is 4238 singleton loops, 208 pairs and two triangles. This proves a dramatic difference in *physical locality* even though the wall needs more independent queries. The joint wall exactly reaches the integer rank at mod16 for depth24; at that depth the same optimal locality and face-code statements apply to the saturated mod16 query problem. Saturation at depth94 mod16 has not been established here.

Replay: generate B_i from the first N+1 half-gaps. Build row run labels, identify leftmost live run with ground for each wall row (only apex for apex version), insert one edge for every live entry to its live parent run. Count loops/multiplicities. Remove ground and traverse the remaining forest; enumerate pairwise tree distances among unique ground attachments, sort d+2, and run Kruskal. The live-edge rank is independently checked against the run-count formula in the preceding note. All results above are exact integer graph calculations.

## 5. Broader transfer

The run graph is an explicit case of Mac Lane's planar cycle-space criterion: pairwise comparison queries are not an arbitrary graph coloring, they are cuts modulo a coherent shared potential. The face parity relation provides an actual error-surviving gluing, not just bracket independence from the associativity pentagon. The anchored left run path is the geometric boundary, akin to the marked Gilbreath Young staircase and the old frieze terminal guard. In contrast, passing to separate apex queries leaves a genuinely long cycle of length N at the tested prime seeds; merely taking all local pairs cannot produce it. The appropriate next step is to impose arithmetic prime relations on the *same* planar quotient and minimize the remaining height reads, not to treat the formal graph as proof of prime behavior.
