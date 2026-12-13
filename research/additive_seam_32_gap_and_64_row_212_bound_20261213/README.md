# No 50-error 32-row seam, and an unrestricted 216-error floor at 64 rows

Write bad for a failed comparison in the additive-address binary seam: addresses x have arbitrary binary covectors f(x), and the edge xy is bad when (f(x)+f(y))(x+y)=0. There is no assumption of quadratic row maps or direction-invariant masks.

**Theorem.** At 32 addresses there is a gap after the exact optimum 48: the value 50 cannot occur, and every nonoptimal assignment has at least 52 bad edges. At 64 addresses there are at least **216** bad edges; the pullback still gives 224, so the unrestricted interval is 216–224. This improves the [204 floor from the rigid hyperplane cross-cost](https://github.com/eliottcassidy2000/math/blob/40aa5ebdb77cf9f15ee801f1aac0b143a3a5d718/research/additive_seam_rigid_hyperplane_cross_cost.md).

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

If any 32-row affine hyperplane is optimal, Hadamard's [cross-cost theorem](https://github.com/eliottcassidy2000/math/blob/94ea61d69056a21195ae0c7bdd45b4941b417a42/research/additive_seam_rigid_hyperplane_cross_cost.md) gives at least 224 overall. Otherwise all 126 affine hyperplanes cost at least 52, so the total B satisfies 31B≥126·52=6,552: each bad pair lies in exactly 31 hyperplanes. This gives ceiling 212 (also even). The following direction check excludes 212 as well.

## Directional parity removes 212

Use Hadamard's [Walsh inversion at the lower endpoint](https://github.com/eliottcassidy2000/math/blob/ed89f3a6407b30ffb6fd2eaceb2850b67fb73f5c/research/additive_seam_rigid_hyperplane_cross_cost.md#directional-parity-excludes-equality-at-204) with the new half budget. For a nonzero normal n let b(n)=104+ε_n be the errors inside either of its two hyperplanes combined, so ε_n≥0. If B=212, the sum of the ε_n is 31·212−63·104=20. For a nonzero address difference d put m_d for its error count. The Walsh transform of m is 2b(n)−B for n≠0 and B at zero, defining m_0=0. Hence
`m_d = (B−104 + sum_(n≠0) ε_n (−1)^(n·d))/32`.
For B=212, this lies between 88/32 and 128/32. Thus the directional counts are three or four. Their sum is 212, so exactly forty of the 63 counts are odd.

But for each direction d the 32 address pairs partition the rows. Summing their bad bits modulo two gives the linear function (sum_x f(x))(d). It is odd in either zero or 32 directions, not forty. This excludes 212. The next section excludes the next even endpoint, 214.


## A binary divisible-code residual also removes 214

Each ε_n is even, so put E_n=ε_n/2. Interpret the multiset containing E_n copies of column n as a binary evaluation code with no zero columns. At address d its weight is W(d)=sum_(n·d=1) E_n. The same Walsh formula rearranges to
`m_d=B−208−W(d)/8`
for all d≠0. Thus W(d)≡8L(d) mod 16 for the single linear direction-parity function L. It also holds at d=0. Append eight copies of L if L is nonzero, nothing otherwise, to obtain a 16-divisible binary code with no zero columns. This is [Euler's divisible-code residual method](https://github.com/eliottcassidy2000/translations/commit/47e722fe931c94fc66ec16410135d0bf0782183d), applied with the new 52-per-half constraint.

At B=214 the multiset length before appending is (31·214−6552)/2=41; the divisible-code length is therefore 41 or 49. In a code with no zero columns the average weight is half the length. Puncturing away the support of a word of weight w halves divisibility: the remaining weight of u is (wt(u)+wt(u+w_word)−w)/2. At length 41 a maximum word must have weight 32, leaving a length-nine 8-divisible code. Its maximum is eight and leaves a length-one 4-divisible code, impossible. At length 49 the maximum is either 48, leaving one nonzero column immediately, or 32, leaving a length-17 8-divisible code. Its maximum is 16, again leaving one. Hence 214 is impossible.

The unrestricted bracket is **216–224**. Counting 64-point affine flats yields bad-edge density at least 216/binom(64,2)=3/28 at every larger rank. No polynomial-degree assumption is needed.

[Replay](replay.js) checks the discrete part-size and incidence arithmetic; the quadratic geometry and stability steps are as above.

## What equality at 216 would require: at least 54 non-eight-colorable halves

A 32-row good graph with exactly 52 bad edges is K₉-free by the same clique argument: a nine-clique would force k≥13 single-bad neighbors, hence at least 9·4−4=32 bad opposite-type edges outside, in addition to the cut's at least 28. But such a graph **cannot be 8-partite**. Here is a stronger small-budget version of the part-size proof.

Suppose an eight-partition exists. Write J=sum_i d_i²/2 and let k=4−J be the number of cross bad edges.

* J=1 gives odd part sizes three and five. There are eight even bad degrees before adding cross edges. Their number changes by at most six, so it cannot be 0, 16 or 32.
* For J≥2 there are at most two cross bad edges. Every part has at least three vertices if J=2, at least two if J=3, and, if J=4, there are no cross errors. Thus each part has a representative incident to no cross error. Their good transversal makes every within-part difference singular and orthogonal to six independent anchored differences, as above. Within a fixed part its differences also pair to zero. Its points therefore lie in a single affine totally singular space of dimension at most two. Each part has size at most four, incompatible with any J>0.
* If J=0, four cross bad edges are present. All vertices initially have odd bad degree, and toggling at most eight vertices cannot move the odd-degree count from 32 to any other allowed value. Hence every vertex meets an even number of cross errors. A simple graph with four edges and all even degrees is a four-cycle. Each part has a clean representative, since that cycle uses only four vertices total, and could not lie entirely in one part. Again the transversal places each four-point part in an affine totally singular two-plane, now with a common four-dimensional nondegenerate orthogonal ambient space. If two part-planes have nonzero polar pairing, their sixteen cross comparisons contain at least four bad edges (a nonzero bilinear form of rank one or two on two bits per side gives four or six ones). Thus all four cross errors must be between those two parts. A third part has zero pairing with both planes. But a totally singular two-plane is its own orthogonal complement in that four-dimensional space, so the third plane would have to equal both, making their pairing zero. Contradiction.

Thus every half with 52 failures has good graph of chromatic number at least nine and clique number at most eight. If a 64-row assignment achieves 216, every half has at least 52, and the total excess over 126·52 is 144. Since all half-counts are even, at least 126−144/2=54 halves achieve 52 and hence have this non-eight-colorable structure. This is a test of the remaining candidate endpoint, not its exclusion.
