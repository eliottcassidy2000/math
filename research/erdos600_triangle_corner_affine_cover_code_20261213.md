# Exact affine corner code for partial cyclic repair on two sheets

Combine the [link criterion for book-preserving covers](https://github.com/eliottcassidy2000/math/commit/203a1cc9178a4da4abeb99c56daf49c4e01620cd) with [the hub MaxCut obstruction](https://github.com/eliottcassidy2000/abstract-structures/commit/73a0e1e405963c26c49283f9d27b312f9a92eb59). Instead of deciding only whether every triangle can become cyclic, keep one bit at each *corner* (v,F) of a triangle F: its value z_(v,F)=1 means the two incident triangle arcs at v point the same way (both in or both out).

## Exact repair code on two sheets

The achievable corner arrays in deck-reversing, triangle-preserving double covers are exactly the solutions of these affine binary equations:

    for every cycle C in the link of v: sum_(F corresponding to C) z_(v,F) = |C| mod 2;
    for every triangle F: sum_(v in F) z_(v,F) = 0 mod 2.

In a deck-reversing cover the corner bits are unchanged by passage to the other sheet. The first equation says that 1-z gives a cut on the link. The second says that each face has either zero or two same-direction corners. Conversely realize each link cut by local out-bits x(v,u). On edge uv use sheet-voltage 1+x(v,u)+x(u,v). Its voltage around F is the sum of its three z corners, hence zero. Edges then lift with consistent orientation, all faces lift, and their prescribed corners are attained. A triangle with zero ones is cyclic; one with two ones is transitive. Thus the minimum number of transitive triangles per sheet is **half the minimum Hamming weight in this affine code**. The terminal objective is a joint minimum-weight problem even if solving the local linear equations is easy.

The zero word is legal exactly when every link is bipartite, recovering the earlier all-cyclic criterion. A cycle basis of each link suffices; it is not necessary to list all link cycles.

## Certificates that apply on any number of sheets

Assign nonnegative weights w_(v,F) to the corners of each face, subject to the constraint that the sum of any two weights in a face is at most one. For each vertex let D_v(w) be the minimum weight of monochromatic edges in a two-coloring of its link, using the designated corner weights. In any triangle-preserving d-sheet cover, the lifted links are identified with the same weighted links. Their total weighted monochromatic count is at least d*sum_v D_v(w). A cyclic triangle charges zero, and a transitive one charges at most one because it has precisely two same-direction corners. Consequently

    number of transitive triangles / d >= sum_v D_v(w).

Choosing all weights 1/2 gives the usual separate link-MaxCut bound. Concentrating unit weights on the hub and zero elsewhere in the five-wheel forces one whole transitive page per sheet, whereas the uniform bound only forces half a page per sheet. Any weights satisfying the two-corner constraints give a valid numerical certificate, whether or not the optimum two-sheet code beats the original orientation.

The code characterizes deck-reversing double covers, not arbitrary higher covers; the weighted inequality does hold for every triangle-preserving cover. Neither assertion is the unrestricted same-order Erdős #600 gap.
