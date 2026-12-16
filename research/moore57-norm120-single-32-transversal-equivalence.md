# The single 32-vertex target is exactly a resolvable transversal packet

In [Euler's five marked component mixtures](https://github.com/eliottcassidy2000/math/blob/c91f63b9736c829bfec81641f38e42e177e05faa/research/moore57-norm120-one-tetrahedron-marked-cover-census.md), suppose the unique source tetrahedron touches one target component of size 32. Here is an exact binary reformulation of that case, with no unmarked lift or rational Gram sufficiency assumption. Existence of the packet below is equivalent to existence of the induced **support incidence chart** of this type; it would not by itself embed in a Moore graph.

## The packet

Take a connected 8-sheeted cover C→K₄ with fibers B₀,…,B₃ of size eight. Between any two fibers the deficiency edges of C are a perfect matching. Seek:
1. A family of 56 distinct four-letter words W, one letter in each fiber, whose projected pairs on **every** two fibers are exactly the 56 pairs outside that fiber pair's missing matching, each once.
2. A family of 28 subsets of eight words, called classes. Each class uses every letter once at every coordinate. Each word belongs to exactly four classes. Distinct classes intersect in at most one word.

There are two exact levels here. Step 1 is a decomposition of the complementary four-partite graph into transversals, not just a packing of codes. Step 2 is a fourfold collection of parallel classes with a linear intersection condition. At any two coordinates its 28 class matchings decompose **four times** the complementary bipartite graph. They must do so simultaneously on all six coordinate pairs, using the same words.

## Necessity

Let A₀ be the source tetrahedron and A_* the other 56 source vertices. On the target let B_* be the 28 vertices outside C. The tetrahedron points attach to the respective B_i by the covering map. Any a∈A_* shares exactly one target neighbor with every point of A₀, because they belong to different components of the source deficiency graph. Those common neighbors are confined to C, so the four contacts of a in C form its word.

Two C letters in different fibers have either no common source neighbor (the matching edge of C) or exactly one (its complement). Their source neighbor, when present, lies in A_*. Within a fiber their one common source neighbor is the corresponding point of A₀. This gives the exact two-coordinate coverage in step 1. Each b∈B_* has eight source neighbors, all in A_* and their words form one class: it shares one source neighbor with every vertex of C, since the components differ. Since a∈A_* has four remaining neighbors outside C, each word is in four classes. Two class vertices cannot share two source neighbors.

## Sufficiency for the support chart

Conversely, create source vertices for the four fiber labels and for the 56 words. Create target vertices for the 32 letters and the 28 classes. Join each label to its eight letters, each word to its four letters and four classes, and use no other cross incidence.

The resulting bipartite graph is 8-regular. Indeed a letter is in seven words (read one coordinate pair), plus its label. The graph is C₄-free: two words have at most one common letter, and if they share a letter they cannot share a class. They also cannot share two classes. The checks for two labels, or a label and a word, are immediate. The target deficiency graph restricts to exactly C on its letters; there is no deficiency edge to the class vertices because each letter occurs exactly once in each class. At each vertex on either shore the 8·7 points reached through an intermediate incidence are distinct, so both deficiency graphs are cubic. The four label vertices are one entire K₄ component on the source. If one additionally requires the earlier bound of at most one source/target tetrahedron, that condition can be tested directly in these two deficiency graphs; it is not hidden in the code definition. This reconstructs the local support incidence matrix, but not the 3130 ambient vertices of a full Moore graph.

## A rank split fixes how the remaining information is stored

Let P be the 56×32 word-letter incidence and Q the 56×28 word-class incidence. Then PᵗQ=J. The centered column-space of P has dimension 28: on each fiber-constant direction P reduces to the same constant vector, and on the 28-dimensional fiberwise-zero-sum space PᵗP=7I−A_C (positive definite). The centered Q column-space has dimension 27, since QᵗQ=7I+J−R_* with R_* cubic. Therefore the 56-dimensional word space splits orthogonally as
```
constants (1) ⊕ centered letter signals (28) ⊕ centered class signals (27).
```
The source deficiency graph on words is precisely the complement of the union of two disjoint adjacency relations: sharing a letter (degree 24) and sharing a class (degree 28). This gives a concrete search interface: first solve the six marked pair matchings, then search 28 parallel classes with their *joint* word-incidence constraints. Aggregate Gram feasibility alone does not enforce either stage.

**Archive transfers.** [F=U+S and the joint Petersen seams](https://github.com/eliottcassidy2000/math/commit/c75293ee8debf6684e2acea5d4bf824f33b4f726) keep two actual contact registers rather than independent marginals; the letter and class registers here must share the same 56 words. The [residue-tree Vandermonde carry](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) retains the identity of the occupied box before reducing its contribution to a count, just as every fiber pair comes with a named missing matching. [The distinct Newton interior theorem](https://github.com/eliottcassidy2000/math/commit/99f2a300886d17db1ae9ab1718197cdca803438f) distinguishes an aggregate moment lift from a realization using distinct slots; the analogous price here is unique pair coverage and class intersection ≤1.
