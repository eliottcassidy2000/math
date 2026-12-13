# No 50-error 32-row seam, and an unrestricted 212-error floor at 64 rows

Write bad for a failed comparison in the additive-address binary seam: addresses x have arbitrary binary covectors f(x), and the edge xy is bad when (f(x)+f(y))(x+y)=0. There is no assumption of quadratic row maps or direction-invariant masks.

**Theorem.** At 32 addresses there is a gap after the exact optimum 48: the value 50 cannot occur, and every nonoptimal assignment has at least 52 bad edges. At 64 addresses there are at least **212** bad edges; the pullback still gives 224, so the unrestricted interval is 212–224. This improves the [204 floor from the rigid hyperplane cross-cost](https://github.com/eliottcassidy2000/math/blob/40aa5ebdb77cf9f15ee801f1aac0b143a3a5d718/research/additive_seam_rigid_hyperplane_cross_cost.md).

## Two parity facts

Inside any affine flat of dimension at least two, all tested directions at each row sum to zero. Summing all tested edge bits by their two row contributions gives zero, and the total number of pairs is even. Thus the number of bad edges is even in every such flat.

In a full binary address space, the bad degree of x modulo two is an affine function of x. Indeed, using the bad bit 1+(f(x)+f(y))(x+y), the terms involving f(x) vanish by the direction sum and the remaining parity is
`1 + (sum_y f(y))(x) + sum_y f(y)(y)`.
On 32 addresses the number of odd bad degrees is therefore 0, 16 or 32.

## Rule out 50 at 32 addresses

The [sharp 32-row theory](https://github.com/eliottcassidy2000/math/commit/e86efc075bf0baf25fd99fe6b3d8b3d8bef7c111) supplies the quadratic model Q(x,l)=l(x) for good edges and its clique bounds. A ten-vertex good clique already forces at least 58 bad edges, and an eleven-vertex good clique is impossible. With a nine-vertex good clique and total at most 50, let k be the number of outside vertices with exactly one bad edge to it. For any outside vertex there is at least one bad edge to the clique if the maximum clique size is nine. The outside 23 vertices contribute at least 19 bad edges by Turán, and the cut contributes at least 46−k, so k≥15. The two nonzero singular directions giving these single-bad-edge vertices each accommodate at most nine. For different clique anchors, opposite singular types have a bad edge. When k≥15, even the most unbalanced allowed type counts, nine and six, give at least 9·6−6=48 bad outside edges. The cut has at least 28 more; hence this case is also impossible.

Thus with 50 bad edges the good graph is K₉-free. Its edge count is t₈(32)−2, whereas [Brouwer's non-partite Turán bound](https://ir.cwi.nl/pub/6791), also restated by [Kang and Pikhurko](https://pikhurko.github.io/E/KangPikhurko05ms.pdf), caps a non-8-partite K₉-free graph here at t₈(32)−3. Hence the good graph is 8-partite. The part sizes are 4+d_i with sum d_i=0. Internal bad edges consume exactly 48+sum d_i²/2. There are only three size patterns:

* All eight sizes are four. Two cross bad edges must be added; they toggle the degree parity at two or four vertices. This leaves 30 or 28 odd degrees, not an allowed count.
* One size is three and one is five. Internal odd degrees number 24. One cross bad edge can alter that count by at most two, still impossible.
* Two sizes are three and two are five. There is no cross bad edge left. Choose one representative from each of the eight parts, giving a good clique. Every within-part difference is singular and orthogonal to all differences of those clique representatives, since a point has just one bad comparison to the transversal. Differences from the same part pair to zero because the part is all-bad, and differences from separate parts pair to zero by the four good crossing comparisons. Thus all within-part differences span a totally singular subspace in the orthogonal complement of any six anchored independent clique differences. Those six have a nonsingular six-dimensional polar Gram matrix (zero diagonal, off-diagonal one), so this complement has dimension four and maximal totally singular dimension at most two. Each part fits into one coset of that subspace and has size at most four, contradicting size five.

These exhaust 50. Together with even parity and the known exact minimum, a nonoptimal 32-flat costs at least 52.

## Lift the gap to 64 and all higher address spaces

If any 32-row affine hyperplane is optimal, Hadamard's [cross-cost theorem](https://github.com/eliottcassidy2000/math/blob/94ea61d69056a21195ae0c7bdd45b4941b417a42/research/additive_seam_rigid_hyperplane_cross_cost.md) gives at least 224 overall. Otherwise all 126 affine hyperplanes cost at least 52, so the total B satisfies 31B≥126·52=6,552: each bad pair lies in exactly 31 hyperplanes. This gives ceiling 212 (also even). Averaging over the 64-point affine flats of any higher address space gives uniform bad-edge density at least 212/binom(64,2)=53/504. In particular the lower bound does not depend on polynomial degree.

[Replay](replay.js) checks the discrete part-size and incidence arithmetic; the quadratic geometry and stability steps are as above.
