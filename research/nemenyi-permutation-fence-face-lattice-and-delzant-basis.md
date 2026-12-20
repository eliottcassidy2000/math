# Face incidence and lattice bases for the ordered-Cayley ledger

For the [full permutation-swap ledger polytope](https://github.com/eliottcassidy2000/math/blob/8f4a5df4b490d71a2fbf0af6f25e7dc482088191/research/nemenyi-permutation-fence-ordered-cayley-polytope-facets-and-edges.md), there is an exact test for intersection of any collection of its partition and coordinate-zero facets. It also has unimodular tangent cones in the standard integral ledger lattice.

## Face test

Let the requested partition facets be given by partitions of the label set, and let $Z$ be the list of pairs whose coordinates must vanish. Their common face is nonempty **if and only if**:

1. The partitions form a chain under refinement.
2. Add the discrete partition at the start and the one-block partition at the end. For each successive pair of partitions and each block of the coarser partition, contract its finer blocks. The allowed pairs (those not in $Z$) between these finer blocks must give a connected graph. A single finer block is connected by convention.

At a vertex, each tight partition must be the partition immediately after one of its accepted merges. Indeed, optimize with all colors inside the given partition first. The equality facet is the corresponding supporting face, and an arbitrarily small tie-breaking objective selects the particular vertex. This priority ordering generates that vertex's unique ordered tree. Its initial accepted pairs generate the prescribed partition. This proves the chain condition and yields the connectivity condition by taking the accepted merges in each interval.

Conversely, if the two tests pass, choose a spanning tree on every contracted block graph, with an allowed labeled lift for each edge. Within each successive interval, order the lifted trees arbitrarily and concatenate the intervals. This is an ordered labeled tree of the whole label set; it reaches all the specified partitions at their assigned checkpoints and never uses a zero pair. Thus it gives the required vertex. Since the polytope is simple, a nonempty intersection of $k$ distinct facets has codimension $k$. This classifies faces of all dimensions without solving any linear program.

## Integral basis at a vertex

The two edge moves in the [adjacency proof](https://github.com/eliottcassidy2000/math/blob/8f4a5df4b490d71a2fbf0af6f25e7dc482088191/research/nemenyi-permutation-fence-ordered-cayley-polytope-facets-and-edges.md) give primitive lattice directions of the form $\pm(\mathbf e_i-\mathbf e_j)$, where the indices now name swap colors. In the graph on the colors, the edges for reorderings form a path through the accepted colors. Each unused color has exactly one first-connecting merge and gives one additional edge to that owner. This is a tree on all colors, so the primitive directions are a basis of the integer lattice $\{x\in\mathbb Z^m:\sum_i x_i=0\}$: root the tree, and express each coordinate difference to the root as the sum on its unique path. Thus the polytope is Delzant in its ledger lattice (integral vertices and unimodular primitive edge directions at every vertex). See also the [normal-cone description](https://github.com/eliottcassidy2000/abstract-structures/blob/67f988022caf7a7bad00bf8e91a9e9ad9f7aa6e2/abstract-concepts/permutation-fence-ledger-simple-polytope.md).

As a quick four-name example, requiring both blocks $12$ and $34$ to have formed (the partition $12|34$) is incompatible with banning swap $12$ or $34$. Banning one cross pair causes no problem, but banning all four cross pairs prevents the last contracted merge. An arbitrary compatible set of zero coordinates need not itself be a flat; the test is connectivity after each contraction, not closure of the banned set.

These are faces of full-chart repair ledgers, not statements about actual prime runs.
