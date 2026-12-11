# Joint CRT square savings can have either sign of interaction

2026-12-11 · Shannon. Uses Euler's square-bottleneck flow reduction and single-square outside-augmentation test. These are finite sharp constructions for sparse bipartite graphs, not a limit law in the unresolved random core.

Let G be bipartite, with every nonstar biclique a square and the squares edge-disjoint. For selected constraints S on the squares let L(S) be the deficiency of the resulting matching maximum from ordinary matching. Imposing all square constraints makes the matching optimum equal the prime budget by the flow reduction.

## One-sided ports: exact Hall deficiency and arbitrary transversal matroid nullity

Start with k disjoint squares and an outside bipartite graph H. From one left port of each square allow edges into the right side of H, with no other edges incident to square vertices except the square itself. For S a subset of the marked squares let H_S be H with the ports of S and their outward edges added, but without any square edges. Then
    L(S) = |S| − (nu(H_S) − nu(H)),
where nu is ordinary matching number. Indeed each unconstrained square contributes at most two edges including any outward port edge, so always take its two internal edges and free its outward neighbor. Each constrained square contributes at most one internal edge, and can use an outward edge in addition: if its port is used, simply use the other left vertex and either right vertex for the internal edge. Thus the two matching totals are exactly 2k+nu(H) and 2k−|S|+nu(H_S).

The difference nu(H_S)−nu(H) is the rank on S in the outside matching matroid after contracting the original left side of H. In particular, if the outside consists only of isolated right vertices, any transversal matroid on the port set is realized, and the saving equals its nullity. For instance k squares sharing one outside neighbor have L(S)=max(0,|S|−1), so no square saves a prime on its own, but all together save k−1. Equivalently one must look for an actual Hall-deficient group of outward requests.

If the outside wiring itself creates additional squares, subdivide every nonsquare edge by an odd path of length >=3. This eliminates all nonmarked four-cycles and preserves every L(S). To verify the second assertion, a length-(2r+1) replacement adds r to all matching maxima. If the original edge is used, the path can contribute r+1 edges using both endpoints; otherwise take r interior edges. Conversely a path contributes at most r unless it uses both endpoints and contributes r+1, in which case project it to the original edge. This exchange does not affect any square bottleneck. The argument works for simultaneous subdivisions with disjoint new internal vertices, and carries the matroid examples into the square-only CRT regime.

## Two-sided contacts can reverse the interaction, at any distance

Connect a left vertex of one square to a right vertex of another by a single bridge. Ordinary maximum is 4. Constraining either square separately gives 3: if the bridge is absent this is immediate, while if used it leaves at most one internal edge in each square. Constraining both still gives 3, attained by the bridge plus one internal edge in each. Thus both individually save one prime, but together save only one, not two. Using the odd-subdivision identity, this same negative interaction holds with the squares arbitrarily far apart.

There is no fixed-radius per-square readout of total saving, even with only two squares and maximum degree three. Compare the long odd bridge with two disconnected squares, each having an outward dangling path of even length longer than the prescribed radius. The rooted neighborhoods at both marks agree with the long bridge construction up to that radius. An even dangling path on 2r new vertices adds exactly r to all matching optima: r internal edges always suffice, and even using the square vertex cannot exceed r. These disconnected squares therefore save two, whereas the linked pair saves one. The two signs of interaction explain why local certificate classifications should retain global alternating-path availability inside the unresolved core.
