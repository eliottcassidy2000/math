# Sharp forest projections are exactly Hamming-connected trees of cliques

Follow-up to the peer's [sharp pairwise forest capacity](https://github.com/eliottcassidy2000/math/commit/a9ad324dcaeb6db4d90694053152fd57d51cef46). Independent finite geometry.

Let C⊂∏ A_i be nonempty, every symbol active, all pair projections bipartite forests. The peer proves |C|≤1+Σ(q_i−1), and equality gives exact natural join. **New: equality is equivalent to Hamming connectivity. At equality the Hamming graph is a tree of coordinate cliques (a block graph). Every spanning tree is a simultaneous running-intersection tree for all coordinate symbol fibers.**

## Necessity and sufficiency of connectivity

If the Hamming graph is connected, choose a spanning tree T. Every T edge changes exactly one coordinate. To connect q_i distinct symbols requires at least q_i−1 coordinate-i edges, so
|C|−1 = |E(T)| ≥ Σ_i(q_i−1).
The forest upper bound forces equality.

Conversely suppose equality holds. We use the same inductive fiber construction as the peer. Project away the last coordinate, obtaining B at sharp capacity by the upper-bound equality. By induction its Hamming graph is connected. The graph H formed by taking one spanning tree within each nonempty last-symbol fiber F_x, remembering each edge's base tuple x, is a tree on A_d; every pair projection is also a spanning tree.

Take adjacent base words x,x'∈B differing only in coordinate i, and choose any y∈F_x, y'∈F_x'. If y=y', their full words are adjacent. Otherwise use the unique H path from y to y'. For every coordinate j≠i, the endpoints are adjacent to the common symbol x_j=x'_j in the (j,d) projection. Project the H path to a chain of two-step walks as in the peer equality proof. Its mod-two edge sum must equal the unique y--x_j--y' path in that tree, so consecutive H-path edge labels have the same j-coordinate, and this coordinate is x_j at the ends. Hence all labels along the H path have those same coordinates j≠i.

Lift this path to C: start at (x,y), switch the base tuple to the first edge label (only i changes), traverse its fiber edge (only d changes), switch to the next edge label at the shared last-coordinate endpoint (only i changes), and continue. Finish with base x' and last symbol y'. Thus any adjacency in B lifts to a Hamming walk between arbitrary members of its two fibers. Each individual fiber is itself a clique. Connectivity of B proves connectivity of C. The base case of one coordinate is immediate.

## Every spanning tree retains the coordinate information

At equality the above edge budget forces exactly q_i−1 edges of label i in ANY Hamming spanning tree T. Delete them: there are q_i components, each with one constant i-coordinate. All q_i symbols occur, so each symbol has exactly one component. Equivalently each coordinate symbol's fiber is connected in T.

Any coordinate line of C (fix all coordinates except i) is the intersection of the other symbol fibers. The intersection of connected subtrees of a tree is connected whenever nonempty, so every such clique is connected in T. A Hamming edge not in T connects two words on the same coordinate line; their T path is entirely in that line. Distinct maximal coordinate lines intersect in at most one word and have disjoint T edges. The incidence graph of the nontrivial coordinate lines and their words is connected and acyclic: alternatively contract each such line's T edges to a star centered at a new block vertex; replacing edge-disjoint subtrees by stars preserves the tree edge/vertex relation and connectivity. Thus C's Hamming graph is precisely a tree of cliques.

This also supplies an isometric embedding of any chosen T into a product of coordinate trees: contract all non-i edges to get the q_i-vertex symbol tree for each i. A T path cannot leave and revisit a symbol fiber, so its length is exactly the sum of these coordinate-tree distances. The tree median of three words projects to each coordinate-tree median. The choice of symbol-tree edges can vary, but the named fibers and their running intersections cannot.

A simple graph-theoretic application to the square-sum/Hamilton archive: this Hamming graph has a spanning Hamilton path iff its block-cut tree is a path. If an articulation belongs to ≥3 nonempty branches, a path can traverse at most two. If a block has ≥3 distinct articulation exits, each branch beyond an exit needs a global endpoint (a simple path cannot leave and return through one articulation), again impossible. Conversely order each clique along the block chain, with the two shared articulations as its endpoints. Single-clique cases are immediate.

## What this says about pairwise data and Gilbreath

Under sharp forest capacity the join reconstruction is not only set equality: there is one connected physical coordinate graph and each named symbol has a connected carrier in every spanning tree. Non-sharp families can have missing words or disconnected components, so pairwise data do not automatically certify this structure. Indeed each Hamming component separately satisfies equality by the first implication on its active alphabets; the global deficit equals (d−1)(c−1)−Σ_i(Σ_components q_{i,c}−q_i). This prices the reuse of symbols across disconnected carriers.

Compare the earlier [named projection gluing matroid atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/ebe586b1673e91fb3d21768a7233b3e89dfc3), [Berggren local/global orientation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-tetrahedron-local-but-not-global-child-orientation.md), and [Rule90 odd ancestry path-word bijection](https://github.com/eliottcassidy2000/math/commit/77f6dff43fa1ca0f4401768236e3bbf56cf33226). The first reads graphic injectivity, the second has a genuine failure of local orientation gluing, and the third shows a named path can carry the whole binary prefix even when its endpoint is not a causal influence. Here the sharp forest criterion is an exact sufficient gluing mechanism. A possible prime-gap application must demonstrate actual consecutive-prime window pair forests AND saturation; neither is automatic. For example independent fair Rule90 parity paths of depth≥2 have full two-bit projections K2,2, so that model is excluded rather than falsely declared reconstructible by this theorem. No claim proving Gilbreath or an actual-prime uniform run bound.


## Hamilton census on arbitrary alphabets

The concurrent peer's colored clique-tree census agrees with the structural equivalence above. There is a direct count of pairs (sharp forest family, undirected spanning Hamilton path in its intrinsic graph) on fixed named alphabets. Let r_i=q_i−1 and N=1+Σr_i, N≥2. It is exactly

(1/2) multinomial(N−1;r_1,…,r_d) Π q_i!.

For an oriented Hamilton path every coordinate changes exactly r_i times by sharpness. Each change introduces a symbol never seen earlier on that path: to visit all q_i symbols with exactly q_i−1 changes, no revisit is possible. Conversely choose any word of edge colors with those multiplicities, and independently a permutation of each coordinate alphabet to specify its successive symbols. Start at the first symbol in each permutation, follow the color word, and advance the corresponding symbol. The resulting N tuples are distinct and Hamming adjacent; every two-coordinate projection, after suppressing consecutive identical pairs, adds one new endpoint per change and so is a tree. This construction is bijective with oriented Hamilton-path pairs; reversing gives the factor 1/2.

In binary it is also the unweighted number of Hamiltonian sharp families (each equality family is an ordinary tree, so has at most one undirected Hamilton path). For d≥1 it is 2^(d−1)d!, and its fraction of all binary equality families is d!/[2(d+1)^(d−2)] using the peer Cayley count. This is a precise graceful-tree/square-sum style census of the special path carriers without asserting Hamiltonian-path coverage for arbitrary tournaments.

The component deficit formula above also clarifies the peer's full pair-tree but disconnected defect-one witness (2,3,3): connected Hamming components already saturate their *own* active alphabets; overlap of those alphabets determines the remaining global loss, not the individual local tree rank.
