# The half-order cutoff for two-batch tree repair is sharp

Use the spent-lie model of [the eight-tree degree law](https://github.com/eliottcassidy2000/math/blob/d806aa31322b3e0321fba55fda6991c6ca092e05/research/ramanujan_two_batch_forest_repair_degree_law_eight_and_cap_decoder.md), with [balanced tree partitions](https://github.com/eliottcassidy2000/math/blob/99ea854984e39175de01bb876a3e9549e1815601/research/bott-batch-capacity-exact-tree-hierarchy-and-census.md) as the other source. The distinction from the [external-endpoint atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/fd99175b2d2ec0e62b9183c7ab92443919ec2a18/abstract-concepts/external-endpoint-on-a-known-gray-arc.md) matters: a tree comparison is one physical cut, not a chord across the current candidate set.

Let B(T) be the least worst-case total edge-cut reads in two batches on an n-vertex tree, whose maximum degree is D. Then
```
D <= B(T) <= max(D,n-D).
```
In particular D >= n/2 guarantees equality. This cutoff is sharp for every D>=2: at n=2D+1 there is a tree with B(T)=D+1.

**Bounds.** To identify a degree-D vertex, read all its incident edges, because its neighbor across each edge gives the same answers to every other cut. For the upper bound, root at such a vertex. Suppose b of its D branches have size at least two. Detach exactly those b branches in batch one. The central component has D-b+1 vertices, so it costs D-b to finish. Each detached branch has size at most n-D-b+1, since the other b-1 such branches have at least two vertices and the remaining D-b have one. Thus the detached branch finishes with at most n-D-b reads. Add b to either finish cost.

**Sharpness.** Join two degree-D star centers and each center to D-1 leaves. Subdivide one pendant edge once. The centers still both have degree D, and the tree has 2D+1 vertices. A strategy of total cost D could read only edges incident to a center on the branch identifying that center. Its first batch is common to both centers, so it can contain only their connecting edge. If that edge is read, the larger side has D+1 vertices and needs D more edge reads in one parallel batch. An empty first batch also fails, since identifying all n vertices with one batch needs all n-1 edges. The upper bound gives D+1.

**Exact next census.** At order nine, B=4 iff two cuts give 3+3+3: with four total reads the only round split whose leaf count reaches nine is (2,2). For D<=5, a centroid gives an upper bound of five. A branch of size four yields a 4+5 split. Otherwise all branch sizes are <=3 and total eight. If there are two 3s, detach both; if exactly one 3, there must be a 2 (else there are six branches), so detach 3 and 2; if no 3, there must be at least three 2s (else there are six or more branches), so detach three 2s. Each resulting largest component gives total cost <=5. For D>=6 apply the general bound above. Consequently the only possibilities are
```
B               4          5          6      7    8
labeled T       1837080    2933280    12096  504  9
```
The first count independently follows by dividing labels into three triples, putting a labeled tree on each, joining them along one of three labeled 3-node skeletons, and choosing the endpoints of the two bridges: 9!/(3!^3*3!) * 3^3 * 3 * 3^4. The partition is unique: an internal edge of a triple cuts a side of size 1 or 2 modulo 3, whereas a bridge cuts a side divisible by 3. At D>=6 the vertex is unique and the counts are 9*binom(7,D-1)*8^(8-D) from Prüfer words. Subtract to get B=5.

The bound and the order-nine classifier were also checked by brute-forcing all cut masks on 1,980 generated labeled trees of orders 2–12. These are tree-location budgets, not bounds on actual prime gaps or evidence of an integer-wall failure.
