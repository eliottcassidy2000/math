# The 84-edge equality chart is a symmetric parallel-class completion problem

In the conditional [84-edge equality chart](https://github.com/eliottcassidy2000/math/commit/6e2ddf02da6af704a21c9b783c34569c2afadcd9), the boundary parts are X,Y,F of sizes 168,168,282 and the exterior is W of size 2632. Each exterior block S_w consists of 3 X points, 3 Y points, and 6 common endpoints in F. [Hardy's mixed-design conditions](https://github.com/eliottcassidy2000/math/commit/d43ce75ac891ce4f2ce2007eb41e614f06b39079) count the witnesses that such blocks provide. Here each block itself demands a **parallel class of 45 other blocks**, and that gives a local-to-global completion equivalence.

## The three simultaneous resolutions

Put T for boundary adjacency and L for the zero-one incidence matrix with rows S_w. Assume the boundary has the prescribed matching within each of X,Y,F; a 9-regular cross graph between X and Y; and no other boundary edges. Impose the boundary Moore identity

    T²+T+LᵀL = 56 I + J.

It says, among other things, that each S_w is independent, different S_w meet in at most one element, and no two members of the same S_w have a common neighbor in the boundary. The boundary degrees into W are 47 on X,Y and 56 on F. (These degrees also follow from the diagonal identity.) Two useful dual readings:
     
- For each f in F, the 56 blocks through f partition X into triples and Y into triples separately. A block belongs to six of these dual parallel classes. Two such classes share one block unless their endpoints in F are matched, when they share none.
- For each x in X, its 47 blocks partition F into six-sets, and the same holds for y in Y. A block of the F group-divisible design participates in three resolutions of each kind. On X alone the 168 nine-sets from Y and the 2,632 triples from W partition the edges of K_168 minus its matching, with no repetitions.

These are all paired via the same blocks, not independent designs.

## Local test and exact lift

For a block w define its required residual boundary

    C_w = (X union Y union F) minus (S_w union N_T(S_w)).

The boundary identity makes the sets removed in that expression disjoint when counted by individual contacts and their T-neighbors. The removed sizes are 33 in X, 33 in Y, 12 in F: for example X loses its three direct contacts, their three matched partners, and the 27 boundary neighbors of the three Y contacts. Therefore C_w has sizes (135,135,270).

An exterior neighbor v of w must satisfy S_v subset C_w: intersecting S_w would make a triangle, and meeting N_T(S_w) would make a quadrilateral. This condition is symmetric in w and v. Moreover the 45 exterior neighbors of w must partition C_w by their blocks; disjointness follows from girth five and the block sizes force an exact cover.

Conversely, take a candidate boundary and incidence satisfying the displayed identity and the block types, and choose for each w an exact cover of C_w by 45 other blocks, **with reciprocal choices and an exterior graph of girth at least five**. Then the whole graph has girth at least five. A triangle or quadrilateral containing only boundary vertices, or two boundary vertices with a common exterior witness, is excluded by the boundary identity. Consecutive exterior vertices cannot produce a triangle through the boundary or a quadrilateral with a boundary edge, by S_v subset C_w. A quadrilateral with three exterior vertices would require two distinct members of one chosen exterior neighborhood to share a boundary point, excluded by the exact partition. All-exterior cycles are excluded by the stated girth test. The assembled graph is 57-regular on 3,250 vertices, so a radius-two ball has 1+57+57*56=3250 vertices and the graph is Moore. Its original two saturated matchings attain the 84-edge equality case.

Thus an exact-cover solver can test each of the 2,632 local columns before enforcing reciprocity and exterior girth. The local cover test is necessary, not sufficient by itself. No equality chart is asserted to exist.
