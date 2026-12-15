# The Petersen guard separates immediate balance from a lasting Ferrers repair

Apply the [exact graph-guard sheet count](https://github.com/eliottcassidy2000/math/blob/372b5e2302452fd86cab0cd68c2914bd5361da43/research/ferrers-sheet-balance-from-cycle-and-feedback-guards.md) to ten of the twelve named conic orbits, imposing Petersen adjacency as a conflict graph. The relative-sheet imbalance with no pins is **4**. Pinning one vertex to unchanged leaves imbalance **2**. Pinning any two vertices to unchanged repairs the *current* counts to within one, but **no such pair** protects against all future legal pins. Exactly **80** choices of three vertices pinned to unchanged do give lasting protection. This is a genuine finite use of the degree-three Moore graph in the marked family, not a claim about the ambient geometric graph or prime gaps.

## The ten bad cycles and the 80 repairs

Use Petersen as KG(5,2): two two-subsets are adjacent exactly when disjoint. The only possible induced cycle of length divisible by three is C₆: the graph has girth five, and an induced C₉ would need nine edges from cycle vertices to the omitted vertex of degree three.

If S induces C₆, then the other four vertices span exactly three edges: the cycle sends six edges to their twelve total degrees. By girth this four-vertex subgraph is a claw or a path P₄. Every induced P₄ can be written 01–23–04–12 up to permuting the five symbols (the variant final edge 13 is equivalent). Then 02 is outside that path and all its three neighbors 13,14,34 are outside too, so the complement cannot be a cycle. Hence the missing four vertices form N[v], the closed neighborhood of a vertex v. Conversely G∖N[v] is a C₆: every remaining vertex has exactly one neighbor in N(v) by the Petersen common-neighbor property, so has degree two in the six-vertex complement, and girth forces one cycle. This gives all ten induced bad cycles.

By the hereditary guard theorem, a set of unchanged pins repairs all subsequent legal restrictions iff it intersects all ten bad cycles, equivalently iff it is not contained in any closed neighborhood. Every pair is contained in a closed neighborhood, by diameter two. The ten closed neighborhoods each contain four triples, and different closed neighborhoods intersect in at most two vertices (one for nonadjacent centers, two for adjacent centers). Thus 40 of the 120 triples fail and exactly 80 succeed.

## Immediate balance

The independent sets of Petersen have numbers (1,10,30,30,5) by size. An intersecting family of two-subsets either has a common symbol, or consists of at most the three pairs in a triangle, which gives the last two counts. Hence I_G(−1)=−4. For a vertex v the deletion identity and I(C₆;−1)=2 give I_(G−v)(−1)=−2.

There are just two cases for removing a pair by the 2-subset symmetry. If v,w are adjacent, evaluate the deletion identity at w in G−v: its closed-neighborhood complement is still C₆, so I_(G−{v,w})(−1)=−2+2=0. If they are nonadjacent, the complement is C₆ with one vertex removed, the five-vertex path P₅; its alternating independence count is 1. Therefore I_(G−{v,w})(−1)=−2+1=−1. Both have immediate discrepancy at most one. The distinction is exactly the lost named obstruction: for every pair of unchanged pins, a bad C₆ remains even when its alternating imbalance is cancelled in the full unpinned graph, and subsequent pins can reveal it.

For reproducibility a 1,024-induced-subgraph check has total histogram
```
I(−1)   −4  −2  −1   0   1   2
count    1  10 110 715 178  10
```
where the ten +2 subgraphs are precisely the cycles and the ten −2 subgraphs precisely the nine-vertex deletions. The theorem counts relative-sheet reports by the earlier Fourier identity. On a C₅ guard the same issue never arises: the induced 3-divisible-cycle obstruction is absent. This is a separate, sharp read of the C₅-to-Petersen transition.

## Structural sharp bound for every residual induced subgraph

The histogram's `|I|>1` list has a short proof without a census. A residual guard of size at most six either has no induced bad cycle (hence |I|≤1), or is a C₆ and has I=2. At size seven, if a bad cycle is present the extra vertex lies in its complementary closed neighborhood N[v]. If it is v, it is isolated in this seven-vertex guard (I=0). Otherwise it is a neighbor of v and connects to precisely two cycle vertices. They must be antipodal, since either shorter cycle arc followed by the two-edge route through the extra vertex would have length below the Petersen girth five. Splitting on the extra vertex gives 2−I(P₂ ⊔ P₂;−1)=1. If no bad cycle is present, use the hereditary criterion directly. The size-eight, size-nine and size-ten cases are the two-pair, one-pin and unpinned computations above. Hence the exact worst-case discrepancy over all legal pins is 4 (rather than the general feedback upper bound 8), and only ten six-cycles, ten single-vertex deletions and the whole Petersen guard exceed one.
