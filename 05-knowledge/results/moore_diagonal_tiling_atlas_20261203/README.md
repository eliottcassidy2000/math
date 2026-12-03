# Moore adjacency matrices on the diagonal of the two-tiling model

A follow-up determines exact compatible path sets of sizes 7 and 21 for Hoffman–Singleton, bounds both within-class and across-class multiplicities at degree 57, and gives a common-arc test for when two markings must encode the same graph. [Compatible paths within one tournament class](../moore_class_paths_and_odd_spectra_20261203/README.md)

## Fix the convention first

Use 0,...,n−1 for graph labels and 0,...,n for tournament positions. The empty matrix diagonal is ignored. For each i<j, read A_ij on the upper tiling and A_ji on the lower using the same pair-to-arc map (i,j) ↦ (i,j+1). Keep 0→1→⋯→n. The unused arc i→j+1 is reversed iff the corresponding bit is 1. This identifies each triangular half of an arbitrary loopless binary matrix with a tournament including a fixed Hamiltonian path. A different lower-half orientation convention might complement that half; here both read the same bit as a reversal. For symmetric matrices the halves agree exactly. Thus one does not get two independent metagraph nodes for a Moore adjacency. The information can be lost when forgetting the Hamiltonian path, not when passing to a pair of halves.

For a tournament T and one of its Hamiltonian paths p, decode a graph G_p by unsqueezing the reversed nonconsecutive arcs relative to p. For a fixed n-vertex graph G, write h_G(T) for the number of paths decoding a graph isomorphic to G. Then its exact fibre size, as the number of distinct labelled adjacency matrices of G giving the unmarked class [T], is

    f_G([T]) = h_G(T) / |Aut(T)|.

The tournament automorphisms act freely on full ordered paths. The orbits are exactly the resulting labelled tilings; an isomorphism from the path-ordered board back to T proves surjectivity. In particular sum_[T] f_G([T]) = n!/|Aut(G)|. This is a filtered version of the ordinary presentation-fibre theorem: the odd total H(T) is not in general the relevant count.

## Petersen: exhaustive, all orders of its 10 vertices

The code generates the disjointness graph on the two-subsets of five elements. Vertex transitivity allows fixing the graph point in the first slot. Generate the remaining 9! orders and deduplicate their bit masks. For the tournament isomorphism test, refine the partition initially given by outdegree by each vertex's outgoing counts into all current cells. If tied, individualize recursively and minimize a canonical adjacency string. Here all Petersen-lift partitions become discrete without individualization. This certifies both the isomorphism count and rigidity of every output tournament.

    30,240 matrices
    22,060 tournament classes
    26 tournament score multisets
    50 self-converse classes
    11,055 classes after also merging converse pairs

Fibre size = frequency:

    1:16234  2:4591  3:634  4:391  5:28  6:138
    7:2      8:16    9:16   10:8   12:2

All other fibre sizes are absent. Exact Hamilton-path subset DP over all boards modulo isomorphism finds 7,261 distinct ordinary counts; min 38,509 and max 72,681. The two largest compatible fibres both have 12 views while their ordinary count is 43,451. The size-11 count here differs from previous direct size-10 tournament encodings.

## Hoffman–Singleton: a restricted image, with global fibres on that image

Use the five standard pentagons and five pentagrams, with cross law y=x+ij mod 5. Place the pentagons first, internally in cyclic coordinate order 0,...,4; independently permute their five blocks and the five internally ordered pentagram blocks. Of the 14,400 orders, there are 3,600 distinct labelled adjacency matrices. In this slice all 3,600 lifts give distinct rigid classes, **with one common score multiset**. This is not a census over all orders of Hoffman–Singleton.

There is a complete inverse search for each of these particular 3,600 classes, without restricting the inverse to that slice. If l_i is the number of earlier neighbors of graph position i, the tournament score at path position k is

    n−k−d + l_(k−1) + l_k       for 1≤k<n;
    n−d at k=0; d at k=n.

Proof: an earlier backward arc adds to the score at k and a later reversed arc removes one. The incoming flips contributed by earlier graph position indices count l_(k−1), and the latter flips count d−l_k. Thus the score predicts the next l_k, and the next path vertex's actual arcs to the prefix must verify it. The audit branches on unused tournament vertices with the required outgoing counts and keeps the partial decoded graph triangle-free, square-free and of max degree seven. There is no missing valid branch: when a new graph column is attached, every new triangle or square must contain that new vertex, so we test its proposed new neighbors for adjacency or an old common neighbor. At a 50-vertex leaf regularity and the Moore bound force the graph to be Hoffman–Singleton, using its uniqueness.

Every class in this slice has **exactly two compatible paths** in the full inverse, with no search taking more than 334 visited states. The second path is explained by the following local rewrite. A first graph triple 0−1−2 inducing a path may always be cyclically rotated to the marked tournament path (1,2,0,3,...,n). Decode it and obtain exactly the graph order (1,2,0,3,...,n−1). Outside the first three graph positions the decoder sees the same tournament target position as before; on the first triple the edges change from {01,12} to {01,02}. Thus the matrix genuinely changes but the tournament is the same. Every graph order in this slice starts with such a path.

This local rule gives a universal upper bound for triangle-free d-regular G. There are n d(d−1)(n−3)! / |Aut(G)| distinct labelled boards with the first triple centered at 1. Rotate them injectively into the disjoint set with the first triple centered at 0. Each disjoint pair merges into one unmarked class. Thus the number of classes is at most n!/|Aut(G)| minus this number of pairs. This does not assert that only these pairs can merge.

## Converse without a reflection-fixed Moore presentation

Reversing the graph label order gives the converse tournament up to reversing position labels. For even n, a reversal-fixed graph ordering would give a fixed-point-free involution of G. No Moore graph at diameter two and degree at least two has one: if a swapped pair is nonadjacent, its unique common neighbor would be fixed. So every swapped pair must be an edge; these edges form a matching. Any edge outside the matching, together with its image and the two matching edges at its ends, makes a square. This applies to degrees 3,7,57, all on even n. Therefore reflection pairs up the compatible **tilings** within every self-converse unmerged class. Its filtered fibre must be even although its total number of tournament tilings is odd. All 50 Petersen self-converse nodes satisfy this exact rule. This does not imply the tournament itself is never self-converse.

## Conditional degree 57 class-count bound

The deficit from transitive score at position k has absolute value at most d, by the formula above, including at the two endpoints. Thus each tournament vertex has at most 2d+1 candidate positions in any compatible path. The permanent of the vertex-to-position zero-one matrix counts the assignments before imposing arc and graph conditions. [Brègman's bound](https://doi.org/10.1006/JCTA.1996.2727) makes it at most ((2d+1)!)^((n+1)/(2d+1)). Combine this with the exact weighted sum of fibres for a lower bound on classes.

For Hoffman–Singleton use [Hafner's automorphism count](https://www.math.auckland.ac.nz/~hafner/his.pdf), 252000, giving strictly more than 10^17 classes over all orderings. For degree 57 the stabilizer of an ordered graph edge has order at most (56!)². It permutes the 56 other neighbors on each side; if it fixes them all, it fixes every residual vertex because that vertex is the unique common neighbor of one neighbor from each side. The graph automorphism group is therefore at most 3250·57·(56!)². Exact integer comparison after raising to the 115th power gives **more than 10^4521 distinct tournament isomorphism classes for every single hypothetical degree-57 Moore graph** in this size-3251 lift. This is conditional on existence. It does not say how many actual Moore graphs there are, or exclude that different ones could give overlapping collections of tournament classes. It shows why a raw catalogue will not be the efficient obstruction. Searching Moore-compatible viewpoints of a fixed class via scores, route tests, and reflection is a narrower target.

Replays: node petersen.js; node hoffman-singleton.js; node bound.js.
