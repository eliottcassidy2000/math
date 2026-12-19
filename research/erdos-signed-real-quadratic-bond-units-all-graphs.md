# Signed bond units over real quadratic fields: exact graph classification

Let G be a finite connected simple graph. Its vertex charges sum to zero and the sum on every connected shore with connected complement must be an integral unit. There is **no positivity requirement**.

* Over a real quadratic field other than Q(√5), the feasible graphs are exactly the trees.
* Over Q(√5), the feasible graphs are exactly those whose blocks are edges, triangles, quadrilaterals, diamonds, K₂,₃, or K₂,₃ with its two hubs joined (the book of three triangles).
* Equivalently, in the golden field the excluded minors are exactly C₅, K₄, K₂,₄.

This extends the [positive real-quadratic classification](https://github.com/eliottcassidy2000/math/blob/6289eba2daeb2beb749e92736cc232ff7024d578/research/real-quadratic-positive-bond-units-classification.md) and uses the [signed K₂,₄ exclusion](https://github.com/eliottcassidy2000/math/blob/2bbbe8db032a9c6e77cc310262b0171a0bd40c32/research/golden-quadratic-signed-complete-bipartite-bond-classification.md). The two new permitted blocks really use the missing sign freedom.

## Necessary minors

Feasibility transfers to connected minors: expand the connected branch sets to cover all original vertices, and sum the charges within each. The shores of any bond still connect in the original graph, since deleting extra edges never destroys these retained paths. Thus any cycle forces a feasible triangle. Over a chosen real embedding, three units u,v,u+v can always be rearranged and signed to exhibit positive units a,b,a+b. Then w=(a+b)/a>1 and w−1 are both units. If N(w)=−1 the equality |N(w−1)|=1 gives Tr(w)=1; if N(w)=1 then Tr(w)>2 and Tr(w)=3. In both cases the field is Q(√5).

Now work over Q(√5). Reducing at 2 gives F₄. On a cycle the cut sums include every contiguous interval, and hence the cyclic prefix marks must be distinct modulo 2. This excludes C₅. In K₄ every singleton and every pair is a bond; four nonzero residues in F₄ must repeat, giving a vanishing pair. K₂,₄ is excluded by the exact six-value opposite-shore menu in the cited signed classification, independently of any bound on the heights.

## These exclusions leave exactly the listed blocks

Let a 2-connected block have at least five vertices. If it has no 4-cycle, then every cycle is a triangle (as a longer cycle yields a C₅ minor). A connected component outside a marked triangle attaches at two distinct vertices by 2-connectivity. An external path between them gives a cycle of length at least four. So start with a 4-cycle. If a vertex lies outside it, the same attachment argument gives an external ear, meaning a path between two cycle vertices with all internal vertices outside. Adjacent endpoints or an ear of length at least three creates a cycle of length at least five; thus the first ear has length two between opposite endpoints. We now have a K₂,₃ subgraph.

More generally, start with K₂,m for m≥3. Distinct rim vertices are joined inside it by a length-four path using a third rim vertex. A hub and a rim vertex are joined by a length-three path. Thus any external ear between such endpoints creates a cycle of length at least five. The only allowable external ear has length two between the hubs and appends one rim vertex. That would already give excluded K₂,₄. Hence the block is on the five vertices of K₂,₃. An added edge between two rim vertices would make a 5-cycle using the third rim and both hubs. The only possible extra edge is the hub edge. For at most four vertices, the 2-connected possibilities are a triangle, quadrilateral, diamond, or excluded K₄.

## Construction and gluing

The known signed charge on K₂,₃ assigns (1,φ−2) to its two hubs and (1−φ,1−φ,φ−1) to the three rim vertices. Joining the two hubs makes no new bond: if one shore contains both hubs, its opposite connected shore consists of a single isolated-in-the-rim vertex, and the hub shore already has the other two rim vertices. If the hubs lie on different shores, their new edge is not internal to either shore. Thus the same vector works on the book of three triangles.

The smaller allowed 2-connected blocks are connected minors of that book: contract a hub–rim edge for a diamond, then delete its diagonal for a quadrilateral or contract a rim edge of the quadrilateral for a triangle. Edges use charges (1,−1). On a block-cut tree add the balanced charge columns of all its blocks. A bond splits just one block: the other blocks lie entirely on one side, since a simple cycle that meets both sides of a bond belongs to one block and the block-cut tree has no alternate route joining distinct attachments. More directly, the intersections of each shore with any block are connected (all paths between block vertices stay in that block unless they leave and return at the same articulation); if two split blocks were present, the articulation on their joining block-tree path would have to belong to both shores. Thus unsplit blocks contribute zero and the unique split block supplies a unit. Over any other quadratic field only edges remain, which covers trees.

All exclusions and constructions are signed. The nontrivial golden graphs can keep the conjugate Frobenius at every unramified prime while preserving unit status, not the positivity sign. This is a graph classification inside a fixed quadratic coefficient field, not a descent to Z or an absolute shtuka.
