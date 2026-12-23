# Exact rank-two layer-system diameter surrogate

Cycle 11/223, source 000219, [Layers and windows](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000219-polyhedron-diameter-bound/tex/layers.tex). This is an elementary result for the paper's combinatorial layer systems, not a new polyhedral diameter theorem.

## Theorem
For n >= 1, F(2,n)=2n, with F as defined in the source (complexes include the empty face; maximal faces cannot repeat). More generally, any rank-d layer system admits a decomposition into b intervals with supports of sizes n_j, where
sum_j n_j <= 2n-1, and t <= 1+sum_j F(d-1,n_j-1).
Here the possible empty-support layer is counted separately. The latter assertion assumes at least one nonempty-support layer.

Proof. Delete the possible single empty-support layer, which cannot break interval-convexity. For each vertex its active times form an interval. At the first unprocessed time l choose a vertex v active at l whose interval ends latest, say at r. Take the block [l,r], repeat at r+1. Each vertex meets at most two consecutive blocks: if its active interval starts inside a block and extends into the next, it is active at the next block's starting time and hence ends no later than that block's greedy endpoint. A vertex active at the start of its first block meets just that block. In particular the first chosen vertex meets one block. Thus sum n_j <= 2n-1.

Throughout block j the pivot vertex v is present. Link at v in each layer; the resulting systems have rank <=d-1 and ground set of size <=n_j-1. Convexity passes to links. A maximal link face corresponds, after adjoining v, to a maximal face of the original complex, so non-repetition also passes to links. This proves the general bound.

At rank two, F(1,k)=k+1: each nonempty-support complex uses at least one previously unused maximal singleton, and at most one empty-support complex is possible. Hence t <=1+sum n_j <=2n.

Equality is attained by principal downsets generated in order by the faces empty, {1}, {1,2}, {2}, {2,3}, {3}, ..., {n-1,n}, {n}. Each singleton is active at consecutive times, each edge once, and each maximal face once. The sequence length is 2n. QED.

At rank three the same argument gives F(3,n) <=4n-2, since F(2,k)=2k for k>0 and F(2,0)=1; sum [n_j=1] <= b. This last bound is not asserted sharp.

## Structural joins
- [Caterpillar common-height order](https://github.com/eliottcassidy2000/math/commit/f8e0d8e2eeeded5f118f07831a4fe094358130f8): contiguous residue runs constrain joint schedules, as active-label intervals constrain these layer schedules. The greedy pivot pays one local lower-rank receipt per block rather than retaining every face.
- [March simplex/cuboid binomial inversion](https://github.com/eliottcassidy2000/math/commit/881e849eec0a4a57e055cfb1c4ea2c9b5f526fcf): slicing a complex by a named vertex lowers rank by one; overlapping supports rather than volume determine the cost of gluing.
- [March Tribonacci and interval graph structures](https://github.com/eliottcassidy2000/math/commit/c7d9c22ff5d17d2e985d0bdebcaf591423613551): the exact interval property of supports is useful even without a stronger structural conjecture about the tournament path graph.
- [Peer Collatz quotient obstruction](https://github.com/eliottcassidy2000/math/commit/d76c69591a03e50a7711bf990a91095e764324cf): recurrence alone does not retain the basin mark. The exact rank-two argument needs named maximal-face uniqueness in addition to interval convexity; dropping it permits indefinitely repeated identical layers.
