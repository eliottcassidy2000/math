# Signed selection is an exact Euler-characteristic register on graphs

Mathematical rotation pass on source 000139: inspected [intro](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000139-p-needs-superlinear-circuits/tex/intro.tex), [invariant array and permutation-network definitions](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000139-p-needs-superlinear-circuits/tex/invariant.tex) (opening sections), and the [signed-selection proof](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000139-p-needs-superlinear-circuits/tex/selections.tex). This is a standalone exact combinatorial/topological extension of that selection lemma, not a proof of the source circuit lower bounds, a cryptanalytic reading campaign, or an extension of cryptographic constructions.

Let a finite bipartite incidence system have left items j, right positions v, and a set A of required left items. A signed selection chooses a nonempty subset of incident edges at each item in A, no edges at items outside A, and at most one selected edge ending at any right position. Its sign is (-1)^(number selected edges-|A|). Let Z(A) be their signed sum, including Z(empty)=1.

## Exact inversion: unique neighbors iff hereditary signed correctness

For every A,
  Z(A)=sum_{B subset A} (-1)^|B| prod_v (1-deg_B(v)),
where deg_B counts incident edges including parallel edges. Indeed first choose any injection of selected edges from left items in B (allowing empty selections at some items), weighting each chosen edge -1. Choices at a right position contribute 1-deg_B(v). Ordinary inclusion-exclusion over which left items are nonempty gives the displayed formula.

Thus Z(A)=1 for EVERY subfamily A of a fixed carrier iff every nonempty subfamily has a right position of degree exactly one. The forward direction is not merely a converse guess: Möbius inversion is explicit. If Z(A)=1 is constant then each nonempty coefficient (-1)^|B| prod(1-deg_B) must vanish, giving the unique neighbor. The reverse implication is the cancellation lemma in the source.

## Exact all-graph failure law

Specialize each left item to an edge of an ordinary loopless multigraph G, with its two endpoints as right positions. For a chosen subset A of edges, disregard isolated vertices of G[A]. Then
  Z(A)=2^u if every connected component is a tree or unicycle,
       0 otherwise,
where u counts unicycle components.

Proof. In a component with m edges and n vertices, every selected edge item uses at least one distinct endpoint, so m>n makes the selection impossible. A connected graph with m<=n is a tree or unicycle. A tree can use exactly one endpoint per edge, leaving one unmatched vertex: each choice of root gives one orientation/selection, n possibilities. Or one doubled endpoint selection consumes both ends of a single chosen edge, and all remaining edge items each consume one endpoint. Remove that edge, root the two resulting components at its endpoints, and the assignment is forced. There are n-1 such selections with opposite sign. The tree's sum is n-(n-1)=1. For a unicycle all vertices must be used and every edge item uses just one endpoint. Leaves force their own chosen endpoint, then two cyclic orientations remain (also for a two-edge parallel cycle). Both signs +1. Components multiply. This is a complete law for every subgraph, not only source's sufficient forest condition.

Therefore a forest carrier is exactly the hereditarily correct graph carrier. One cycle yields factor two, disjoint cycles multiply, and two cycles in one connected component erase the entire selection sum. A cactus with several cycles may have Z=0 although each individual cycle has Z=2; aggregation cannot ignore connected bridges between lobes.

## Exact geometric interpretation

For a simple incidence system (one edge per item-position pair), define the polyhedral complex X(A) inside the product of simplices indexed by required items. A cell corresponds to a choice of nonempty subsets S_j of the neighbor sets, with the S_j pairwise disjoint. Its dimension is sum_j(|S_j|-1), so the Euler characteristic of X(A) equals Z(A) exactly.

If a neighbor v is private to item j within the remaining carrier, linearly contract the j-th probability-vector coordinate toward its vertex v. No other item can contain v, so this remains in X(A); it gives a deformation retract to the complex with that item removed. Thus the source's recursive singleton-neighbor condition even guarantees contractibility, not just Euler characteristic one.

For a graph tree component, each vertex-cell is an all-single selection, named by the unmatched root. Its one-dimensional cells are precisely doubled-edge selections connecting the two possible roots. The complex is literally that tree. For a unicycle it is two isolated points. For a multicyclic component it is empty. Hence the topological statement agrees with the exact signed count and retains the physical root mark.

A true hypergraph counterexample to inferring coverage or matching from the signed result: take two items sharing exactly the same s>=2 positions and no private position. Their disjoint-simplex product is homeomorphic to S^(s-2). Map a pair (x,y) of probability vectors with disjoint supports to z=x-y, which has sum zero and L1 norm 2; the positive/negative parts recover x,y. Thus Z=1+(-1)^(s-2). For s=3 a legitimate matching exists but signed sum is zero, not one; the complex is a circle. For s=4 it is a sphere with Euler characteristic 2. This is a literal 3-to-4 transition distinct from the graph-only pseudoforest law.

## Replay

Enumerated all ordinary graphs with at most five labelled vertices (including empty graph). For each, direct expansion via all edge subsets B was compared to the pseudoforest formula. All 1099 graphs agreed. The proof covers all finite graph sizes and multiple edges.

Three archive connections: [marked cactus coefficient and threshold classification](https://github.com/eliottcassidy2000/math/commit/3f7abc5874bff91632731e544c5f56ff5cd46fdc), [charged cactus cut polynomial](https://github.com/eliottcassidy2000/math/commit/7eaa83024d6736ff56f72bf628987ab9c05de7f1), [Petersen seam matching](https://github.com/eliottcassidy2000/math/commit/49ec24d07758e64f2db54532ddbe2311f15b6e90). Each has a different exact meaning of a cycle and an attachment, and the signed selection records a genuine topological multiplicity.
