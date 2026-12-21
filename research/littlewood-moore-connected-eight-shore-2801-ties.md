# A connected eight-shore bank exists: 2,801 far-endpoint ties at depth six

All claims are conditional on a degree-57 Moore graph. Fix any root and work with its 57 breadth-first leaf shores. Each pair has a perfect matching, each shore has 56 vertices, and there are no edges within a shore. Use the [eight-shore component lemma](https://github.com/eliottcassidy2000/math/blob/2f5fa7abce7b26c21b9417c55e98a00310ad3fdf/research/hardy-moore-eight-shore-components-divisible-by-56.md): for a connected component C of an eight-shore bank, the sheet count k is a multiple of seven and at least 14, and any leaf in an unselected shore has k/7 neighbors in C, in distinct shores. By the [one-swap argument](https://github.com/eliottcassidy2000/abstract-structures/blob/783ff635fc3d89e51074d38b5147223e51886dbb/concepts/marked-path-jet-comparison/moore-one-shore-swap-2802-ties.md) we may start with at most two components. If there are two, the smaller has k=14,21, or 28.

## 1. A swap joins the bank if the surviving small component has at most three pieces

Delete one old shore b. The remainder of C is six-regular and its components cover the seven retained shores. A piece has at least six sheets by its radius-two ball of size 37. Let U be any union of pieces, with s sheets, and let the other pieces have k−s. Between U and the other pieces there are 42s(k−s) cross-pairs of vertices in different shores. Such pairs are nonadjacent and have no common neighbor in the seven retained shores; there is also no common neighbor among the root or the first-level vertices. Each pair has a unique common leaf neighbor. If it belongs to the deleted shore b, it must belong to C. The number of pairs accounted for there is at most 49s: each of the 7s U vertices has one matching neighbor in b, which has at most seven neighbors in the retained shores. Thus at least
    42s(k−s)−49s
pairs have their common neighbor in the 49 unselected shores.

Call an unselected shore good for this bipartition if it has such a common neighbor. Each one accounts for at most 7s(k/7−1) = s(k−7) such pairs: count the one outgoing matching edge to that shore from each of the 7s U vertices, and use that its endpoint has at most k/7−1 further neighbors in C. Hence the number of good shores is at least
    ceil((42(k−s)−49)/(k−7)).
Every vertex in an incoming shore hits a surviving piece of C because it had at least two C-neighbors and loses at most one. Every component of the new eight-shore graph contains an incoming vertex. So it suffices that the graph on the surviving pieces, joining two pieces if some incoming vertex hits both, is connected.

One piece needs no condition. For two pieces choose the smaller side (s≤k/2); the bound is positive. For three pieces, each can be isolated only if its own bipartition fails. This case requires k=21 or 28. Summing the three lower bounds before rounding gives (84k−147)/(k−7), which is 115.5 for k=21 and 105 for k=28. Both exceed 2·49. Thus some incoming shore is good for all three bipartitions; three vertices with no isolated vertex form a connected graph.

## 2. Some deletion does leave at most three pieces

A six-sheet piece on seven shores is impossible here. Every vertex in such a piece sees all vertices of every different retained shore in at most two steps (one direct neighbor and five distinct length-two destinations). By girth, any vertex in the removed shore can have at most one neighbor in this piece. But the removed shore has only k≤28 vertices in C and is incident to all 42 vertices of the piece by the matchings. Contradiction. Every piece therefore has at least seven sheets.

For k=14 or 21 this already suffices. For k=28, suppose every deletion leaves four pieces. Each piece then has exactly seven sheets. For any two deleted labels b,b′, restrict both decompositions to the six shared shores. Each old piece still induces a 5-regular graph on 42 vertices, and stays connected: any component has at least 1+5+20=26 vertices. The two partitions on the shared shores therefore agree, as each connected 42-vertex piece lies inside a piece of the other restriction, also of size 42.

These compatible partitions define four global parts of C. To see consistency, label the pieces by their partition on a fixed reference shore for every deletion not removing that reference shore. Two such deletions agree on every common shore, so the same labels assign each vertex a unique part. Every edge belongs to one deletion that avoids both its endpoints' shore labels and the reference label, so no edge crosses the global parts. This contradicts connectedness of C. Thus some deletion leaves at most three pieces and Section 1 yields a connected eight-shore bank.

## Endpoint consequence

Use the [reparented-pin construction](https://github.com/eliottcassidy2000/abstract-structures/blob/541568875317705f58fb6df363084bb7f1562c75/concepts/marked-path-jet-comparison/moore-eight-shore-reparented-pins.md) with c=1. There are **2,801 positive ties at dyadic depth six** for the far endpoint. No mass-50 equality is needed. This removes all pins, not the gap to 1,730. In counting, the starting breadth-first tree has 3,249 edges, and removing the connected bank deletes 448 of them.
