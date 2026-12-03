# Which oriented edges can a collection of cuts recover?

A binary cut panel gives the two *labelled rectangular adjacency blocks* across a named cut. A cut entropy reports only the sum of their binary ranks. Here the richer panel gives an exact benchmark for the information a cut can transmit. Throughout, cuts are chosen in advance and the recovery requirement is uniform over orientations of a given simple graph. A fixed set of already oriented edges may be removed from the unknown graph $G$.

**PROVED.** Assign each vertex its $b$-bit membership address in $b$ cuts. The observations specify every orientation on edges between different addresses. Among vertices with one address they specify no edges. Consequently:

| Additional observation | Necessary and sufficient condition for recovering every orientation |
|---|---|
| None | Every address class induces an independent set in $G$. |
| Labelled outdegrees | Every address class induces a forest in $G$. |

For the second row, subtract the observed wins and the already locked wins at each site from its recorded degree. The remainder is precisely its outdegree in the unknown graph inside its address class. In a forest, the required outdegree orients a leaf's only incident edge. Remove the leaf, update the neighbor, and repeat. Conversely an internal undirected cycle can be made directed, then reversed without changing any degree or any observed edge. More generally for a specified orientation, every alternative reverses a balanced set of edges, decomposable into directed cycles. Thus that orientation is individually determined exactly when its unobserved directed graph is acyclic. A cyclic *undirected* graph with an acyclic orientation is an important boundary for the uniform theorem.

The minimum number of chosen panels is therefore $\lceil\log_2\chi(G)\rceil$ without degrees, and $\lceil\log_2 a(G)\rceil$ with them, where $a(G)$ is the vertex arboricity, the minimum number of induced forests in a vertex partition. Assign a distinct binary address to each color. This proves sufficiency as well as necessity. Replacing raw panels by entropies keeps the necessity implication. Rank compression can introduce further ambiguities. For example two cuts first lack enough endpoint addresses for a complete graph at **five** vertices. With two cuts $K_5$ has at least one invisible edge even before computing ranks. The bipartite obstruction graph $K_{3,3}$ requires one raw panel. These numbers refer to edge observation, not to crossing numbers.

## The recorded Hamiltonian path and its closing chord

**PROVED.** On an $n$-vertex Hamiltonian path chart, fix the directions of the path and of its closing chord, whether open or closed. The unknown graph is $G_n=K_n-E(C_n)$. For $n\ge3$ its vertex arboricity is exactly $\lceil n/4\rceil$.

Every set of four consecutive vertices induces a forest in $G_n$: at $n\ge5$ it is the complement of a four-vertex path, itself a four-vertex path. At order four the whole unknown graph is a matching. A short leftover consecutive block also induces a forest. Conversely five sites contain ten pairs, of which at most five are in the locked cycle. They leave at least five unknown edges and must contain an undirected cycle. The same applies to every bigger class. Partition into consecutive blocks for equality.

It follows that labelled degrees, the locked boundary, and $b$ optimally chosen raw panels determine every chart exactly through order $4\cdot2^b$. At order $4\cdot2^b+1$, **every** fixed panel design has a pair of distinct chart fillings with identical observations. At $b=0$ the first invisible cycle is literally the pentagram. The two opposite directed pentagrams are the only ambiguous five-site fillings for either fixed boundary orientation. At $b=1$ the first uniform failure occurs at 9, at $b=2$ it is 17, and at $b=14$ it is 65,537. The threshold comes from the capacity of a forest block. Primality is an additional arithmetic condition. The separate no-degree complete-graph thresholds at $b=1,2,4,8,16$ are $3,5,17,257,65537$.

The two directions of the hidden pentagram give the same regular closed tournament up to relabelling. Opening the same boundary arc separates their ordinary path counts into 11 and 13. The impossible blue connection in the colored metagraph is a different failure at the next level of description, where even permitted local endpoints must be paired compatibly. [Endpoint pairings, restoring queries and prime clocks](FIVE.md) · [The two icosahedra](GEOMETRY.md)

## Counting every possible degree-and-cut record

**PROVED using the classical graphical-zonotope count.** Let $e_\times$ be the number of unknown edges between distinct addresses and let $G_i$ be the graph of unknown edges within address $i$. The number of different joint records of degrees and raw cut panels is
\[
                    2^{e_\times}\prod_i f(G_i),
\]
where $f(G_i)$ is the number of acyclic subsets of its edges, including the empty subset. Thus at the first five-site ambiguity the count is exactly $31$ for $32$ potential fillings. One degree record has a two-element fiber and the other 30 have singleton fibers. The formula counts image records, assigning each record weight one independent of its fiber size.

For a single graph on named vertices, distribute one unit for each edge to the winner of its orientation. Allowing fractional splits gives the Minkowski sum of the segments $[e_u,e_v]$, the graphical zonotope. Its lattice points are precisely the integral orientation degree vectors: in a fractional assignment with integral totals, every vertex incident to any fractional edge is incident to at least two. A cycle of fractional edges therefore exists. Moving mass cyclically preserves totals until some edge becomes integral. Repeat to obtain an orientation with the specified totals. The classical lattice-point formula for the graphical zonotope counts the acyclic edge subsets. With the cross-edge directions observed, simply take the product of the internal image sizes and allow all cross-edge orientations. [Postnikov, *Permutohedra, associahedra, and beyond*, graphical zonotopes](https://math.mit.edu/~apost/papers/permutohedron_full.pdf)

There is also a fiber-size bound independent of the lattice-point formula. If the internal graphs together have cycle-space dimension $\beta$, specifying the $\beta$ nonforest directions leaves only a forest to recover. Each fixed record therefore has at most $2^\beta$ completions. The bound is attained by independent directed polygons. For example concatenate $k$ copies of the opened five-site pentagram chart by ordinal sums, fixing the cross-arcs and the degree at each named site. Independent choices of its hidden cycles give $2^k$ labelled completions with Hamiltonian counts $11^{k-j}13^j$ for $0\le j\le k$. The count identifies their number of 13-choices, while the $k$ cycle orientations identify their positions. [Degree-identical open pentagon pair](FIVE.md)

## Scalar entropies of independent reversals

**PROVED.** Suppose $k$ distinct arcs can each be reversed independently in a labelled host. One cut entropy takes at most $2k+1$ distinct values across these $2^k$ states. Reversing one arc alters at most one entry of each rectangular block. Its effect on each rank has magnitude at most one. The cube has Hamming diameter $k$, so the integer range of one reading has length at most $2k$. Even if later cuts are chosen adaptively, at least $\lceil k/\log_2(2k+1)\rceil$ readings are required to distinguish every state. When $k=4$ this lower bound is two, attained on both Fermat hosts in [the explicit construction](LIFTS.md).

For a known source with one unknown arc reversed, a probe cannot detect an edge whose endpoints have the same membership bit. Along the no-change branch of an adaptive decision tree, the collected membership bits must still color every allowed candidate edge properly to distinguish the unchanged board from all single reversals. Thus the chromatic obstruction applies to this detection task as well. In the Fermat experiment only a known matching of four arcs is under consideration. The two calculated scalar probes solve that calibrated problem on the full physical board.

Run the [forest and address checker](cut_check.py) to enumerate all chart fillings through order six with the optimal panels, and to check the sharp failure at five before any panel is taken.
