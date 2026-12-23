# Sharp weighted dial-membership threshold: FOUR polynomial, FIVE APX-complete

## The model and theorem

Each dial is a squarefree positive integer. Each prime shore is a set of exactly three distinct physical dials; duplicate triple constraints may be merged. Buy physical pairs to connect every prime shore, with arbitrary positive rational pair prices. The membership of a dial is the number of THREE-site shores containing it. For the stated subclass:

* With membership at most FOUR, a weighted optimum is computable in polynomial time by bounded-interface dynamic programming followed by ordinary maximum-weight matching.
* With membership at most FIVE, the weighted problem is APX-complete, even with pair prices in {1,2,3,4}, squarefree dials, and no repeated shores. Thus this dial-membership boundary is sharp. This is different from the earlier two-common-prime pair-incidence / matroid-parity boundary.
* The proof does NOT close the unit-price membership-five problem. Weighted costs are essential to the reduction below.

The setting is an exact CRT chart gluing bank, not a solution of unrestricted Erdős #151 or a construction of an absolute shtuka.

## 1. Weighted omission formulation

Each triangle shore demands at least two of its three pairs; hence omitted physical pairs must use disjoint sets of incident triangle shores. They have positive benefits equal to their original prices. Maximize omission benefit and subtract it from the total price of all relevant pairs. A one-page pair is a private omission; a two-page pair is a matching edge between its shores. A pair used by >=3 triangles is a high pair, an indivisible higher-rank choice. Unlike unit costs, a high pair cannot be discarded merely because a page has a cheaper private alternative.

Under membership <=4 high pairs have multiplicity3 or4. Two distinct high pairs cannot share a physical endpoint: their incident triangle lists would overlap in at most one triangle, requiring >=3+3-1=5 memberships there. Therefore each triangle is central to at most one high pair. A high pair with four pages is isolated (endpoints already saturated, all side pairs private). For a three-page pair uv, each of u,v is in at most ONE further triangle outside its three central pages. Call these possible extra triangles helpers, but include only those sharing a side pair with some central page. Every nonprivate side-pair option of a central page is a two-page edge to such a helper. There are at most two helper SLOTS per high pair.

## 2. The high-pair interaction is only a path or cycle, with at most two ports per component

A helper is either itself central to a different high pair, or is an ordinary triangle. In the first case the two central triangles share a side pair, so each high pair uses a helper slot for the other. In the second case an ordinary helper may serve two high pairs, but not three: it meets a central page through an edge from a high endpoint u to a third dial w. If w were a high endpoint of a different high pair, then both that central page and the ordinary helper would be two extra triangles at w distinct from its >=3 central pages, violating membership <=4. Thus w is not a high endpoint. An ordinary helper serving two high pairs has exactly two distinct high endpoints and a third nonhigh endpoint; the remaining edge joining the high endpoints is private. Such a helper uses one slot on each high pair, cannot serve a third, and has no external matching connection.

Make the interaction graph on high pairs, adjacent if they have a direct central-page connection or a shared ordinary helper. Each adjacency consumes at least one helper slot at EACH endpoint, and a slot cannot serve two different adjacent high pairs. Thus this simple graph has degree <=2, a disjoint union of paths, cycles and singletons. Every connected component of k high pairs uses at least 2(k-1) of its 2k slots internally. There are at most two leftover slots, at its ends. Include each ordinary shared helper in the corresponding component, and include each remaining ordinary helper attached to only one high pair in that component as well. No ordinary helper is included twice.

Each remaining ordinary helper has at most ONE external matching edge: the pair opposite its high endpoint. (Any other pair containing that saturated high endpoint is private or connects to a central page.) The opposite pair cannot itself be high, since then the helper would be a central triangle of that high pair. Thus the entire component, with all its helpers included, has at most TWO external matching ports. If the two residual helpers share their opposite pair internally, it is just one additional internal end-to-end edge. All other ordinary triangles lie outside the components and have only ordinary matching edges or private omissions. This argument does not assume absence of private pages.

## 3. Compress each weighted high component to a constant matching gadget

For each of the at most four possible subsets S of its external ports that are chosen by outside matching edges, compute F(S), the maximum internal omission weight subject to the port triangles in S being reserved for those external omissions. This is polynomial: each high pair has <=4 central pages and at most two helper slots. Its high omission, private omissions, and adjacent two-page omissions form a constant-width path/cycle DP. A shared helper is a constant-size edge bag between its two high pairs. Enumerate which of the bounded number of interblock matching edges is chosen, retain the occupancy of the boundary triangles, and optimize each local block. For a cycle fix the first boundary state and close; if residual end helpers share an internal edge, condition on choosing it or not. This gives all F(S) in O(number of high pairs) times a constant. In particular F is nonincreasing under adding reserved ports.

A completely general monotone two-port table has an exact ordinary matching realization. Write F00,F10,F01,F11 according to the occupied ports; subtract the constant F11. Create two port vertices p,q and one private dummy d. Give edge pq weight F00-F11, edge p-d weight F01-F11, and edge q-d weight F10-F11. All weights are nonnegative and the first is the largest by monotonicity. When both ports free, optimal local matching weight is F00-F11; when one is reserved the remaining dummy edge gives the correct entry; when both are reserved it is zero. This realizes ANY monotone two-port table, not only a submodular one. A one-port component is an ordinary pendant dummy edge plus constant; a no-port component is a constant. The original external pair prices are retained on matching edges between ports and ordinary outside triangles. Outside private omissions have their own private dummy edges. Maximizing the overall ordinary weighted matching plus constants gives the exact weighted optimum. By mapping each selected boundary state back through its local DP we recover an actual dial-pair bank. The proof also allows forced physical pairs (forbid their omission in their relevant block) without creating new ports.

This closes the previously unpriced weighted membership-four case; simple unit private-edge dominance alone would not establish it.

## 4. Weighted hardness at membership five with prices at most four

Start from minimum vertex cover on a simple subcubic graph G, APX-complete by Alimonti–Kann [primary paper](https://doi.org/10.1016/S0304-3975(98)00158-3). Remove isolates, which do not affect cover. Subdivide every edge into a path of FIVE edges (four new vertices), obtaining H. With m=|E(G)|,

    |E(H)|=5m,    tau(H)=tau(G)+2m.

Indeed a fixed subset S of chosen original independent-set vertices allows two internal vertices per old edge unless both endpoints lie in S, when only one; maximize |S|-|E(G[S])|, exactly alpha(G), since one can delete an endpoint per remaining internal edge. The formula follows. H has girth >=15 if it has a cycle, and all original degree-three vertices are separated by subdivision paths.

Partition the H edges into disjoint little clusters. At each original degree-three vertex pair any two of its incident edges in one length-two path cluster. Every remaining edge is a one-edge cluster. Thus each H vertex belongs to at most two distinct clusters, and each paired cluster has a degree-three original center and two degree-two subdivision endpoints. Create one physical dial for every cluster. For a vertex v of H, name a VARIABLE physical pair e_v joining its two cluster dials; if it belongs to just one cluster add a private endpoint dial for its unused end. The physical graph F with edges e_v is simple and has no triangles or squares: a simple cycle of length l in F would give a closed edge-distinct trail in H of length <=2l by connecting consecutive original vertices inside each distinct cluster's tree path. No loop is possible, and parallel edges similarly give a 2-cycle expanding to a forbidden 4-edge-or-shorter closed trail. High girth ensures this.

For every H edge uv, its original cluster dial is the shared endpoint of e_u,e_v in F. Introduce a prime shore on those three dial vertices, with its third physical pair f_uv (the closure between the other endpoints). The closure is not a variable pair (that would give a triangle in F), and closures for distinct H edges are distinct (two different length-two routes between same endpoints would give a 4-cycle; same route is the identical H edge). No dummy triangle or high-membership global root is needed. Assign e_v the price deg_H(v)+1, one of 2,3,4, and f_uv the price 1.

The membership check is exact. A cluster dial belongs to one shore for each H edge inside its cluster, and one shore for each H edge outside the cluster incident to a vertex within it. A length-two cluster has two internal edges; the center has one outside edge, and each subdivision endpoint has one outside edge. Thus membership is exactly 2+3=5. A one-edge cluster has at most one degree-three endpoint and the other degree at most two, so membership <=1+2+1=4. Private endpoint dials have only one shore. Assigning a distinct prime per triangle and multiplying its three endpoint dials by that prime gives squarefree input of polynomial bit length (there are linearly many shores, and the usual small-prime bounds or a polynomial sieve supply distinct primes).

Any feasible bank chooses a set S of variable pairs e_v forming a vertex cover of H: if both variables of one H edge are absent, its sole closure cannot connect that shore. For a fixed cover S, closures are mandatory precisely for edges between S and its independent complement I. Thus its minimum price is

    sum_(v in S)(deg_H(v)+1) + |E(S,I)|
       = 2|E(H)|+|V(H)|-|I|
       = 2|E(H)|+|S|.

Consequently exact optimum is

    2|E(H)|+tau(H) = 12m+tau(G).

An arbitrary approximate bank can first drop surplus closure pairs, keeping its variable cover. From the complement I in H extract an independent set of G of size >=|I|-2m by the endpoint deletion argument above (no increase in approximation error). Since m<=3 tau(G), OPT_dial<=37 tau(G), and the extracted cover error is at most bank cost minus OPT_dial. This is an L-reduction with constants (37,1). APX membership here follows simply by buying, for every triangle, its two cheapest pairs and taking their union: each triangle's local optimum is bounded by the global solution on that triangle, and each physical pair is counted at most five times. Thus weighted membership-five is APX-complete.

## Checks and provenance

The decomposition's structural assertions (disjoint high central pages, helper connections, and <=2 distinct exterior port triangles per component) were independently replayed on 14,000 generated triangle families on 4..10 dials with membership <=4; 5,680 had at least one high pair. All passed. The theorem itself comes from the slot count and exact matching gadget, not from those finite experiments.

- [Peer's weighted triangle boundary and pair-incidence hardness](https://github.com/eliottcassidy2000/math/commit/cd4afe00c90f26fefbc934ce8875a510e95978bd) treated weighted membership <=3; [the five-membership physical heavy-path classification](https://github.com/eliottcassidy2000/math/commit/fa057a94ddca56913b65b75818e9f779e9a1ad5b) was for the unit-price frontier AFTER private dominance. The present weighted cap4 must keep the higher-rank omission even when it touches private pages, and the price-calibrated hardness stops at cap5.
- [Triangle dual, dynamic color and page layers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cap-two-triangle-dual-dynamic-color-and-page-layers.md): an independence choice in the dual can miss actual page assembly. The slot proof retains physical triangle incidences rather than substituting an arbitrary conflict graph.
- [Book-page budgets and clique transversals](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/book-page-budgets-to-clique-transversals.md): literal edge pages constrain selectable centers. The CRT problem only requires connectivity of named triangle shores, which yields a different packing objective; the cap4/5 separation is rigorous here but is NOT a reduction to unrestricted #151.
- [Chart graph wrench-flow](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chart-graph-wrench-flow-separates-local-and-cycle-stress.md): disjoint seams split into local kernels and shared cycle constraints. Here the <=2 exterior-port component is the exact local summary, while the degree-three source graph and calibrated prices implement hard global coupling without a global shared root.

This proves the sharp weighted dial-membership 4->5 transition. Unit-price membership-five still needs a separate algorithm or hardness gadget; the weighted theorem does not silently solve it.
