# A low-defect ninth Moore branch is unique for a fixed coloring

**Conditional on a degree-57 Moore graph.** Fix a root, eight branches, and a coloring of their leaves. At most **one** of the 49 possible ninth branches extends that same coloring with at most **66** monochromatic edges. If one reaches **50**, *every other* ninth branch adds at least **164** monochromatic edges just on its new matchings; at most four of those 48 other branches can add fewer than 168. Here the leaf colors on each new branch are independently optimized. This strengthens the [earlier pooled squared-budget argument](moore57-nine-branch-maxcut-two-extension-bound.md) by keeping the marked residual at each site.

## Restrict the signed residual before taking a norm

Fix one ninth branch j and its extension, with e monochromatic edges. Use the notation from the earlier note: T is its total sign, s_i the nine branch sums, d_x its monochromatic degrees, g_y the sum of the nine neighbor signs at an omitted leaf y. Let b and U be the monochromatic count and total sign of the fixed eight-branch core. The full adjacency identity gives the exact deficit budget
$$
\sum_{y \text{ omitted}}(g_y^2-1)\le D=52e+T^2-\sum_i s_i^2-2688.
$$
Indeed the difference is the nonnegative term $4\sum_x d_x(d_x-1)$. At every omitted leaf, g_y is odd. Delete the neighbor in branch j to recover the marked *eight*-neighbor sum h_y. Then
$$
 (|h_y|-2)_+ \le |g_y|-1\le (g_y^2-1)/4.
$$
For any other ninth branch k, independently minimizing monochromatic new edges costs exactly $224-\tfrac12\sum_{y\in k}|h_y|$. Hence its total is at least $b+168-D/8$. Moreover the sum of positive shortfalls in **new** edge costs from 168 over all 48 alternative branches is at most $D/8$ (each branch is bounded by its own portion of D).

If e=50, the known profile restrictions give T²=144 and Σs_i²≥24, so D≤32. Every alternative costs at least 164 new edges and the sum of integral shortfalls from 168 is at most four.

## Uniform uniqueness up to 66

There are two bounds on $T^2-\sum_i s_i^2$. The nine-branch count satisfies $4T=e_+-e_-$, and Cauchy gives an upper bound $e^2/18$. Also the eight-branch cover is 7-regular, so $|U|\le2b/7$. Writing $s_j=T-U$ gives
$$
 T^2-\sum_i s_i^2=2TU-U^2-\sum_{i\ne j}s_i^2\le e b/7.
$$
For e≤66, any other extension has at least
$$
 504-\tfrac{13}{2}\cdot66+b-\tfrac18\min(66b/7,66^2/18)
$$
monochromatic edges. This continuous piecewise linear bound is minimized at $b=7\cdot66/18=77/3$, with minimum $845/12>70$. (The true counts are even.) So a second extension at 66 or less is impossible. This gives a direct low-cost witness rejection rule; it does not assert that a 50- or 66-defect coloring exists, nor that the Moore graph does or does not exist.

The analogy with the [fixed-port atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fixed-pole-fringe-and-petersen-odd-holonomy.md) is the need to keep the named return until after removing a port. Here forgetting the pointwise nine-input odd residual loses the sharp suppression of competing extensions. The [two-deleted-row resolvent](moore57-two-deleted-rows-marked-resolvent-cycle-type.md) also retains marked data, via a different spectral observable; neither test implies the other.
