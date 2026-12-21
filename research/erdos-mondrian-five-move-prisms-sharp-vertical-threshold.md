# Five moves are necessary and sufficient for a genuine vertical prism dissection

Take the same equal-height parallel square and regular hexagonal prisms. A [four-move dissection must preserve height](https://github.com/eliottcassidy2000/math/blob/ed95fcca3d6b22e73dea5c799baa47d80c7883bd/research/erdos-mondrian-four-prism-moves-must-be-horizontal.md), after aligning bottom heights. The threshold to permit a genuine vertical shift is **exactly five**, and its onset is controlled by a simple torsion test of the signed endpoint ledger.

## Exact construction, with an arbitrary vertical shift

Start with the [published four-move planar dissection](https://github.com/kanicoro0/regular-polygon-four-translations), extruded through height \(h\). On one nonnull planar color \(P\) with move \(v\), cut the height at \(h-\eta\) for any \(0<\eta<h\). Keep all three other moves unchanged. Replace the move on \(P\times[0,h-\eta]\) by \((v,\eta)\) and the move on \(P\times[h-\eta,h]\) by \((v,\eta-h)\). The two translated pieces tile precisely the original target prism for that color: the height intervals become \([\eta,h]\) and \([0,\eta]\). Thus there are five distinct moves, two genuinely vertical. If \(\eta/h\) is irrational, the vertical components generate a group of rational rank two. This is the sharp count threshold, not an optimality theorem for the number of connected pieces.

## Height torsion is the only route to two vertical directions at five moves

Let \(G\) be the integral span of move differences in any such dissection and write \(q=[Z]\) in \(\mathbb R^3/G\), where \(Z\) is the upward height vector. The [vertical coset flag](https://github.com/eliottcassidy2000/math/blob/8d6ae48a439faa98b4a7fa8c9855cb3059e2cd16/research/erdos-mondrian-prism-integral-endpoint-cancellation.md) gives
\[
  (\delta_q-1)(T_{P,d}-T_{Q,d})=0
\]
for the signed endpoint measures of the two actual bottom polygons in each direction \(d\). A finite measure invariant under shift by \(q\) is zero if \(q\) has infinite order. If \(q\) has finite order \(r\), its coefficients must be constant on \(r\)-point orbits. At an unshared side direction, either polygon's measure has positive mass *at most two* and negative mass at most two (two opposite sides, with any coincident endpoint terms canceled). For \(r\ge3\) no nonzero invariant measure of this kind exists, since any nonzero integral coefficient would require at least \(r\) occurrences of its sign. Thus in all these cases the directional counts vanish for both polygons on their unshared directions. There is at most one shared direction, and its count vanishes on each polygon by telescoping the remaining directions.

The planar integral argument then forces the two hexagon periods and one square side into the **horizontal part of the actual group** \(G\). This reserves three rational dimensions for horizontal vectors. For a bank with \(k\) moves the vertical projection therefore has rational rank at most \(k-4\) whenever the height class has infinite order or order at least three. In particular **a five-move bank whose vertical projection has rational rank two must have \(Z\in G\) or \(2Z\in G\)**. The construction above realizes \(Z\in G\) and rank two. The order-two alternative is excluded below.

The cutoff two is the mass of the unresolved signed endpoint measure of an opposite side pair. It is not a bound obtained from the Euclidean dimension of the prism.

## Order two is impossible for a rank-two vertical bank

Suppose \(q=[Z]\ne0\) has order two. For an unshared side direction, center the polygon and write its endpoint measure as
\(\delta_u+\delta_{-u}-\delta_v-\delta_{-v}\), with all classes in the actual quotient. If it vanishes, \(v=\pm u\). If it is nonzero and invariant under \(q\), its positive and negative parts must each be an entire two-element \(q\)-orbit. Their masses are each at most two, so there can be no cancellation, and necessarily \(2u=2v=q\). In particular the property \(2u=q\) propagates along every unshared side, whether its measure vanishes or not.

For the hexagon, removing the two opposite shared sides (if any) leaves paths of three consecutive vertices, with radii \(u,v,w\) satisfying \(u+w=v\). If any unshared side had nonzero measure, propagation would give \(2u=2v=2w=q\) on one of these paths, contradicting \(2u+2w=2v\). If no side is shared, the whole six-cycle is available for propagation and the same contradiction applies. Hence all unshared hexagon measures vanish; telescoping makes the possibly shared one vanish too. Both full hexagon periods belong to \(G\).

If any square direction has nonzero measure, it is unshared (the shared direction already agrees with zero for the hexagon). Then \(2u=2v=q\) for the adjacent square radii \(u,v\); both doubled sides \(2(u+v),2(u-v)\) lie in \(G\). Together with the two hexagon periods they give **four** independent horizontal generators and leave no genuine vertical shift for a five-move bank. Otherwise all square measures vanish and one full square side belongs to \(G\), so the vertical rank is at most one for five moves. Thus **every five-move bank of vertical rank two has \(Z\in G\)**. The irrational wrap construction realizes exactly that alternative.

The local obstruction is the coexistence of a two-element torsion orbit, the three consecutive hexagon radii, and the two opposite directions of a square. It is stronger than counting the number of available coordinates.
