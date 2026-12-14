# Order 31: cap one has at most 162 edges

An unrestricted cap-one graph on 31 vertices has **at most 162 edges**. Thus the usual uniform two-site page lift of any 31-vertex cap-one base gives at most **648** cap-two edges at order 62. It cannot meet the 652 target set by the [current cap-one upper bound at order 62](https://github.com/eliottcassidy2000/math/blob/13012b5dc87f1fd603d680e4d4b46057553222ec/research/erdos600_order62_cap_one_upper_651_20261214.md). This is distinct from the [zero-through-four fiber ceiling on the 27-line base](https://github.com/eliottcassidy2000/math/blob/17c603b9384bd928b11354e82981dd4ed7591553/research/hardy_erdos600_order62_zero_through_four_fiber_ceiling_20261214.md).

## Local incidence reduces to one equality case

Every edge is on exactly one triangle. Put r_v=d_v/2, x_v=r_v−5, e=3T, D=e−155, C=T−45. The [neighborhood count](https://github.com/eliottcassidy2000/math/blob/182db5da1ca1be095e65274c8a04a70ea6b9a436/research/erdos600_same_order_gain_through_sixty_one_local_degree_charge_20261214.md) gives Σ_(u~v)x_u≤C−9x_v. Let H be the positive vertices, h=|H|, P their total charge and L=P−D the absolute negative charge. Each edge of H contributes at least two to the sum on H. A negative vertex of charge −a contributes at most a(10−2a)≤8a in absolute value. Also every triangle has degree sum at most 34, so at most two of its vertices are high, and e(H)≥max(0,5h+P−T). Therefore
```
9P−Ch+2 max(0,5h+P−T) ≤ 8(P−D).
```
The degree-sum bound yields e≤31·34/6 and e is a multiple of three. For e=168,171,174 one has C=11,12,13; using h≤P and the linear branch in the maximum gives (13−C)P+8D≤2T, contradicted already by P≥D in each case.

At e=165, T=55,D=C=10. The linear branch yields 3P+80≤110, so P=10 and L=0. If any x_v≥2 then Σ_(u~v)x_u≤10−18<0, impossible without negatives. Thus 10 vertices have degree 12 and the other 21 have degree 10. The induced high graph has at least five edges from its triangle incidences; the local neighborhood count bounds its degrees above by one. It is a perfect matching. At each high vertex the neighborhood count is exactly saturated (6+5+11·4=55), so it meets every triangle.

## Five matched pairs would force a multiple of 16 low vertices

For a nonadjacent pair of high vertices, saturation gives exactly six common neighbors: one on each of the six triangles through either vertex. All these are low because the high graph is a matching. For a matched pair the two low-neighborhoods each have size eleven, intersect in exactly one vertex and thus together cover all 21 low vertices. Call this unique intersection z_i for matched pair i. Between two matched pairs, summing the four cross-intersections gives 4·6=24. In terms of the two covering pairs it equals 21+1+1+[z_i=z_j]. Thus all five z_i are one vertex z. That vertex has its full degree ten already used by the high vertices.

Each of the remaining 20 low vertices now chooses precisely one endpoint in each of five high matched pairs. Mark it by that binary word. If a word w uses a high endpoint in coordinate i, the edge to that endpoint has one triangle. Its third vertex cannot be high (w does not see the other endpoint), nor z (z has no low neighbors). Its word agrees with w at i and differs in the other four coordinates, because the low–low edge has only one page. For each i this pairing is an involutive bijection, so word multiplicity is invariant under flipping all bits except bit i. These five moves generate the even-parity subspace of F₂⁵ (their pairwise sums include all weight-two vectors). Hence the number of marked low vertices is a multiple of 16, contradiction to 20.

For the lift consequence, any mask on a 2×2×2 page has at most 12 edges, and the complete mask gives two pages on every edge. Thus the template's maximum is exactly four times its base edge count. The bound does not constrain arbitrary order-62 cap-two graphs.
