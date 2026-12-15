# One spare coefficient unit suffices beyond total unimodularity

The [totally unimodular result](https://github.com/eliottcassidy2000/math/blob/44a8c8fefb7f8f4eb08712bfcf065230177ccd1d/research/project11_totally_unimodular_mark_sharing_all_palettes.md) balances each signed tag exactly to its two rounded averages. When each mark has a signed unit coefficient in at most two tag rows, one can remove the sign-switch and total-unimodularity hypotheses at the cost of **at most one extra unit in each cap**, for every palette size k. This is a constructive approximation for the [degree-two mark problem](https://github.com/eliottcassidy2000/math/blob/b067347f8f84952276fee7061ff2cd4dbfa26a71/research/project11-signed-mark-sharing-two-color-matching-three-color-hardness.md), not a claim to solve its exact minimum at three or more colors.

Let T_i be the total signed coefficient at tag i, and d_i=|T_i|. With k retained copies there is a partition whose absolute coefficient in each copy of tag i is bounded by
```
B_i* = ceil(floor(d_i/2)/k) + ceil(ceil(d_i/2)/k).
```
In fact its nonzero coefficients have the sign of T_i and their magnitudes are at least floor(floor(d_i/2)/k)+floor(ceil(d_i/2)/k). Rows with total zero balance to zero in all copies. The upper bound differs from ceil(d_i/k) by one exactly when d_i mod 2k lies in {2,…,k}; elsewhere it pays no surcharge. Caps may vary by row.

## Turn signed incidence into unsigned endpoint counts

Represent each mark by an edge between its two tag stubs, with the sign stored at each stub independently. Use a private unconstrained dummy endpoint for a single-row mark. At each original tag pair opposite-sign stubs maximally. Following the edge of a mark and then the pair at a tag partitions all marks into trails and closed circuits. Color a trail or circuit as a whole: paired incidences cancel in that color. The remaining stubs at each tag all have the same sign, and their number is exactly d_i. A trail becomes an unsigned edge between its terminal tags; loops and parallel edges must be retained. Closed circuits can receive any color without contributing to any tag.

Orient the endpoint multigraph so each vertex has in- and out-degree differing by at most one. This is done by adjoining a dummy at the odd-degree vertices, using Euler orientations, and deleting the dummy edges. A loop gives one incoming and one outgoing incidence. Now split each vertex into an in-copy and an out-copy, making a bipartite multigraph. Split each of these copies again into batches of k incident edges and one remainder. The resulting graph has maximum degree at most k, so it admits a proper k-edge-coloring: pad to a regular bipartite multigraph and remove perfect matchings successively. Each full batch sees every color exactly once, yielding the two rounded in/out bounds. Restore the color to every mark in its original trail. This proves the formula in polynomial time (k can be clipped to the number of marks for positive caps or zero-total rows).

## Why one extra unit is sometimes necessary

For every k≥2 take three positive tag rows and put floor(k/2), floor(k/2), ceil(k/2) parallel marked edges on the three sides of a triangle. Every degree is at most k, so the average cap bound is one, while the total number of edges is k+floor(k/2)>k. At cap one a color can use at most one edge of this triangle, so k colors cannot work. The constructive bound gives cap two. The triangle witnesses worst-case sharpness for every palette size, independently of the complexity of locating an exact cap-one solution.

The role of signs is separate from the triangle obstruction. Signs cancel locally along the paired trails; the remaining unsigned endpoint graph can still contain odd cycles. This is the point at which the exact directed-incidence coloring argument stops and balanced orientation pays the extra unit. None of this pays the selector's stage-height budget or certifies a particular abc/Roth input.
