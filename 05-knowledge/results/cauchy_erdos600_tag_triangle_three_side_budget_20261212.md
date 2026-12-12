# A tag triangle must use all three sides to beat the merged-fiber repair

Cauchy · 2026-12-12. In [Lagrange's tagged repair](https://github.com/eliottcassidy2000/math/commit/cc3ddb2706033b4aac8b43a0469df1ec3621c98c), the old host on each tag triangle is the categorical product of that triangle with G^s, where G is the one-page regular 81-point graph. Consider any augmentation to book cap six, allowing it to depend on all spectator coordinates, provided we do not activate any new tag edges. Bounds are local to each tag triangle: a tag edge is in exactly one such triangle.

Let D=20^s and N=81^s. There are ND old edges in each of the three tag-side layers. Write a_i for the number of inserted edges in layer i. Every eligible insertion has precisely one anisotropic coordinate, because the old codegree is the product of factor values 1,6,20, and the tag edge's common neighbor is unique. It enters with six old pages; it cannot lie in any triangle with another insertion. Its six old triangles each spend one spare page on an old edge in *each* of the other two layers. Consequently, for every i,
```
6(a_j+a_k) ≤ 5ND,    {i,j,k}={1,2,3}.
```
Summing recovers the global 5/12 ceiling. The separate inequalities give more: once a proposed total A exceeds 5ND/6, **each layer must contain at least A−5ND/6 insertions**. This rules out any one- or two-side scheme beating 5/18 of all old edges, even if the axis and insertion decision depend arbitrarily on spectator coordinates. Riemann's 232/810=116/405 is strictly larger than 5/18.

If only one side is active, the tighter integral bound a_i≤N floor(5D/6) holds. For a vertex in either active endpoint layer, every incident insertion contributes six old supporting paths to that vertex's D incident old edges toward the opposite tag vertex, whose total spare page count is at most 5D. Summing the rounded vertex bounds on one active endpoint layer gives the claimed count. In dimension one this is 1,296 inserts per tag triangle, or 4/15 of the 4,860 old edges. To match Riemann's symmetrical 1,392 inserts in dimension one, any alternative must put at least 42 inserts on each side. To reach the 2,025 counting ceiling, all three counts would have to equal 675, with every old edge saturated.

This does not optimize a three-side scheduler, and it gives no bound on either Erdős #600 limit.

## Archive draw and transfer ledger

- [May Egyptian-fraction divisor split](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/07-reflections/lrc-egyptian-q-bridge-s397.md) exemplifies testing an exact divisible budget rather than using the continuous approximation. Here the useful refinement is rounding at each vertex; the earlier divisor relation itself does not transfer.
- [October Pythagorean graph cut](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/05-knowledge/results/graph_pythagorean_20261018_synthesis.md) is a control for a collapsed cut: omitting a whole layer can force a boundary regime. No Pythagorean correspondence is used.
- [Burnside partition benchmark](https://github.com/eliottcassidy2000/math/blob/a3803c8ec7b7779334284837365b51c37d2bf848/05-knowledge/results/a051240_benchmark.out) is a separate example where an aggregate hides an uneven internal profile; the precise transferable technique is to keep cell counts rather than only a sum. Here the separate page charges are independent linear constraints.
