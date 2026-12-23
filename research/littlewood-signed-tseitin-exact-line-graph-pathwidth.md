# Signed Tseitin width is exactly line-graph pathwidth plus one

2026-12-23. Extends [cycle 000176 signed cut-walk bottleneck](https://github.com/eliottcassidy2000/math/commit/d587d282a88613697deb91c4171394b1ce51890a). The remaining issue there was whether nonmonotone vertex toggles could beat monotonicity. They cannot: the threshold is a standard linear width of the line graph, not an unrestricted exponential-state search parameter.

Let G be connected with at least one edge. Let B(G) be the minimum, over walks A from empty to V toggling one vertex at a time, of max |delta(A) union delta(A triangle {v})|. Write L(G) for its line graph. Then

    B(G)=pw(L(G))+1.

Moreover a monotone vertex ordering always attains the same value. Combined with the peer signed Walsh theorem, normalized signed local Tseitin measures for odd total charge first become impossible at width pw(L(G))+1. The [peer nonnegative theorem](https://github.com/eliottcassidy2000/math/commit/2d795c833974eef14f7738fd8462ae4fb0335570) gives the earlier threshold tw(L(G))+1. The signed/nonnegative gap is precisely pw(L(G))-tw(L(G)), not merely a strict finite example.

## Lower bound: turn ANY cut walk into a node search of the line graph

Use the node-search model introduced by [Kirousis and Papadimitriou, Searching and pebbling](https://www.sciencedirect.com/science/article/pii/0304397586901465): searchers occupy vertices, graph edges are cleaned when both endpoints are guarded, and cleared edges can become recontaminated along paths avoiding searchers. Its minimum searcher number equals pathwidth plus one (vertex-separation equivalence). Their result applies to arbitrary, not only monotone strategies.

A line-graph vertex is an original G-edge; a line-graph edge belongs to the clique of a G-vertex v shared by its two original edges. At state A guard exactly delta(A). Maintain the invariant that every line-graph edge in the incident-edge clique of a vertex v in A has been cleaned and has not recontaminated. At the empty state this is vacuous.

To toggle a vertex v, first place searchers on every unguarded edge of D_v=delta({v}); then remove those not in the new cut. The simultaneous maximum set is
    delta(A) union D_v = delta(A) union delta(A triangle {v}),
precisely the allowed bottleneck. At the middle step every line-graph edge of v's clique is cleaned. Every previously cleaned clique of other vertices in the new A' stays clean: while adding guards contamination cannot increase, and while removing excess guards the separator delta(A') is kept occupied. The remaining possibly dirty clique edges are associated with vertices outside A'. In the line graph any path from an internal G-edge of A' toward an outside original edge must meet an original edge crossing delta(A'); likewise an edge already incident to a guarded cut vertex cannot pass contamination through that guard. Hence the invariant persists, including when a vertex is toggled back out and we no longer require its clique to stay clean. At A'=V every clique edge is clean, all line-graph vertices have been visited (when their original endpoint toggled), and all guards may be released. For the single-edge G case the claimed threshold is trivially 1.

This gives a valid node search with at most B(G) guards. The node-search theorem implies pw(L(G))+1<=B(G).

## Upper bound: derive a monotone vertex order from ANY path decomposition

Take a path decomposition of L(G) of bag size at most pw+1. Each G-edge e has an interval of bag indices I_e. For each G-vertex v the incident edges form a clique in L(G), so the intervals I_e over all incident e share a common index t_v (interval Helly). Choose one such index per v and sort vertices by t_v, breaking ties arbitrarily.

When processing v, every original edge in delta(A) union delta(A triangle {v}) either crosses from an earlier to a later vertex or is incident to v. Its endpoint times bracket t_v inclusive, so its interval I_e contains t_v. Thus all simultaneously required edge guards occur in the bag at t_v. Every monotone step costs at most pw+1. This proves the upper bound and monotonicity.

Conversely, given any monotone order, associate to every G-edge the interval between its two endpoint positions (both inclusive). Edges incident to the same original vertex have intervals meeting there, so these bags give a path decomposition of L(G) with maximum bag size equal to the cut-union bottleneck. Thus the correspondence is constructive in both monotone directions, and the node-search step establishes that arbitrary toggles cannot improve it.

## Unbounded separation already in degree-three trees

For the complete binary tree T_h of height h>=2 (root level 0), the line graph has treewidth exactly 2: degree-three stars give triangle bags and the original tree connects those bags. Hence its nonnegative first impossible width is 3.

A lower bound for pw(L(T_h)) follows by embedding a copy of T_(h-1) in L(T_h) as a subgraph: map each vertex of a rooted child-subtree to its entering original edge. Parent-child adjacencies are present in the line graph (sibling edges may add extra adjacency, which cannot decrease pathwidth).

The complete binary tree T_j has pathwidth at least ceil(j/2). Here is the elementary recursion: in a path decomposition of any tree, take one vertex in its first nonempty bag and one in its last nonempty bag; the intervals for the unique connecting tree path cover the entire bag index range. Removing this path leaves every nonempty component with pathwidth at most the old width minus one. Every tree path in T_j misses at least one rooted full T_(j-2) (if it traverses the root it can enter only one grandchild branch on each side; if not, the opposite root-subtree survives). Hence pw(T_j)>=1+pw(T_(j-2)), with bases 0 and 1. Therefore
    signed first impossible width >= ceil((h-1)/2)+1.
The gap is unbounded as h grows, while the maximum degree stays 3 and the nonnegative obstruction stays at width 3. This explains why the 15-site first strict separation is not accidental. A depth-first monotone order gives O(h) simultaneous guards, so the separation order is logarithmic in the number of vertices for these trees.

The same identity specializes to line graphs of complete graphs, grids and Moore-graph candidates; the unbounded tree gap follows without assuming any unresolved Moore existence or search complexity conjecture.

## Archive dictionary

* [Source/sink quiver star flips](https://github.com/eliottcassidy2000/math/commit/9c44ac4b3bbbb23aaacfc3ef2a91c942db851e51): the vertex parity toggle becomes an actual separator-controlled search, not a Hamiltonian invariance.
* [Treewidth/pathwidth separation in near-minimal seam graphs](https://github.com/eliottcassidy2000/math/commit/9fd15dd6f0c80d67dd1a0bfc0aa1cbf957c8f890): this pre-existing separation now exactly equals the signed-vs-positive Tseitin threshold gap after taking line graphs.
* [Moore disjoint edge-parity receipts](https://github.com/eliottcassidy2000/math/commit/3157aa08d3b3c931cbe8cc8be79287a8c1a57fb0): all edges incident to a named port must be read together; the clique interval Helly step is precisely what reconstructs a valid global ordering.
* The tree topology is the parent-plus-three and degree-two versus degree-three axis the user has repeatedly highlighted: a path's line graph has both widths 1, a degree-three branching tree keeps treewidth 2 but line width grows. This is a literal separation of local positivity and sequential signed reconstruction, not a proof about actual prime signs or the polynomial hierarchy.

