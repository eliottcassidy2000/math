# The first nonintegral coordinate-fiber bank is a unique heptagon

The [finite one-entry refresh model](https://github.com/eliottcassidy2000/math/commit/0a2c5e9dc588cd1a988751bc3590505f567bd5a1) reduces controlled binary edits to a graph matching. For an unread fresh draw over a larger alphabet, the units are full coordinate fibers instead. Their fractional disjointness problem has an exact integrality criterion: the fiber-intersection graph must have no induced odd cycle of length at least seven. Seven is sharp, and the seven-fiber obstruction has **only one geometry**, up to coordinate and symbol permutations. This describes an arbitrary allowed fiber bank, not the assertion that a particular Ferrers score favors those seven fibers.

Let the tile space be [q]^d, q≥2. A fiber fixes all coordinates but one. For a finite bank of distinct fibers let z_L≥0 be an attempt rate of the entire fiber L. An unread one-entry rule is feasible exactly when ∑_(L∋x) z_L≤1 at each tile x. A disjoint family is a zero-one feasible point; randomized disjoint families give their convex hull. An external mean-attempt bound may be imposed on such a randomization afterward. The integrality claim here concerns the capacity polytope before intersecting it with a cardinality budget.

## Why the odd holes are the whole obstruction

Take the graph with one vertex per fiber and adjacency defined by intersection. Any two distinct fibers meet in at most one tile. Three pairwise meeting fibers must be concurrent: otherwise their intersections give a closed three-step walk in which successive steps use different coordinate directions, and no coordinate can be changed just once on a closed walk. Thus every clique of fibers has a common tile. The capacity inequalities are exactly the clique inequalities, while disjoint families are the stable sets of this graph.

This graph has no induced diamond (K_4 with one edge removed). The triangles of a diamond share two fibers, and both would have to be concurrent at those fibers' unique intersection; the missing edge could not be missing. Every odd antihole of length at least seven contains such a diamond: in the complementary cycle labels use {0,2,4,5}. An induced 5-cycle is also impossible. On an induced cycle of length at least four the two intersections on each fiber are distinct (else its two neighbors would intersect), so it traces a closed walk with no consecutive repeated direction, including across the join. Each used direction occurs at least twice. In five moves there can be at most two directions; two directions must alternate and cannot do so on an odd cycle. A five-antihole is the same graph.

By the [Strong Perfect Graph Theorem](https://annals.math.princeton.edu/2006/164-1/p02), the fiber graph is perfect exactly when it has no induced odd cycle of length at least seven. The clique-capacity polytope of a perfect graph is the convex hull of its stable sets: for rational z with denominator M, replicate vertex L into a clique of Mz_L copies; [Lovász's replication lemma](https://www.sciencedirect.com/science/article/pii/0012365X72900064) preserves perfection, and all cliques now have size at most M. An M-coloring decomposes the copies into the required M stable sets. Conversely on an odd hole, setting the cycle rates to 1/2 and all other rates to zero is feasible but is outside this convex hull: its total rate on the cycle exceeds the independence number. This proves the claimed if-and-only-if for **every** fiber bank.

For q=2 the closed walk changes each coordinate an even number of times, so there are no odd holes at all. In d=2 only horizontal and vertical fibers exist and their graph is complete bipartite. Thus nonintegrality needs at least three symbols and three varying coordinates. The plane of square-grid fiber directions is a real integral control; a five-cycle is not a hidden test there or in higher coordinate dimension.

## Exact seven-cycle geometry

An induced seven-cycle must use directions with multiplicities 3,2,2. Indeed two alternate and cannot close, and four directions would need at least eight steps. Call the triple direction A, and the other two B,C. Its three A's cut the cyclic sequence into three positive gaps of lengths 2,1,1. Normalize the unique double gap to B,C by choosing orientation; there are just two possible words:

    A B C A B A C,     A B C A C A B.

In the second word the B fiber from step 2 and the A fiber from step 6 intersect (the shared fixed C coordinate has made its return), creating a forbidden chord. The first word, up to permuting all used symbols, is represented by this actual rectangular-grid walk:

    000 → 100 → 110 → 111 → 211 → 201 → 001 → 000.

Directly, every two nonconsecutive lines in different directions prescribe different values of their common fixed coordinate, so there is no chord. The A coordinate visits three distinct symbols (a nontrivial closed three-step return cannot use only two); B,C each use two. All seven fibers therefore lie on a single three-dimensional coordinate bank with active grid 3×2×2. In its fiber graph the independence number is three; the feasible all-half assignment uses 7/2. Equal witness scores along the seven fibers can be realized by setting all shared intersections to zero and each private symbol to one, so this gives a strict fractional advantage on that allowed-line bank. No cyclic change of alphabet or restriction to a finite field is needed for the geometry.

The number of induced seven-cycles in the full d-dimensional q-symbol fiber graph is exactly

    3 · binomial(d,3) · q^d (q−1)^3(q−2).

Choose the three directions and the triple one, fix all other coordinates, and order B,C by their coordinate labels. The starting A and traversal are forced by requiring the double gap to begin B→C. Then choose the ordered three A symbols and the ordered two symbols in each of the other directions. There is no further rotation or reversal factor. Direct enumeration gives 648 for q=d=3, 10,368 for q=4,d=3, and 7,776 for q=3,d=4; the same replay finds no C5 on any of them or on the q=2,d=5 graph.

Longer primitive obstructions also exist: replace one move of an induced hole by a three-move detour through a fresh coordinate (out, old direction, back). The new old-direction fiber lies entirely in the parallel layer, while the two fresh-direction fibers meet old lines only at the original endpoints. No chord is created. From the unique seven-cycle this realizes every larger odd length with enough dimensions.

## Scope and archive links

This is a geometric obstruction for a *restricted refresh rule*, not for every maximal coupling. Compare the [square and hexagonal cut controls on the Moore graphs](riemann_pollock_graphic_hall_moore_tiling_transition_20261210.md) and the [four-to-six witness shift under an extra parity mark](riemann_pollock_rare_quarter_moore_circuits_and_three_way_calibration_20261210.md). Those models track cycles in the underlying graph. Here they are cycles of **intersecting lines**, so the girth-five Moore polygon is specifically excluded by the two-axis closure rule, and adding the third axis first creates a seven-cycle. The older [tournament seven-cycle ambiguity](https://github.com/eliottcassidy2000/math/commit/9841a5a4ae5037f57b14d517622e930e4f5da3e4) is a different seven-point phenomenon; it supplies no graph isomorphism. A next test is to ask whether the actual Ferrers score, rather than an arbitrary score prescribed on a fiber bank, can expose a strict ternary integrality gap.
