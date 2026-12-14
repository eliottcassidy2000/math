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

## Even adding two or four surplus copies does not reach 652

At order 62 the pagewise lifts of any cap-one base on **29 or 30 vertices** with *at least two copies per vertex* have at most 650 edges. The fiber sizes need not be equal. Together with the 31-vertex result, this excludes all mostly-double lifts of cap-one bases at orders 29–31 as paths to the 652 target. It does not cover arbitrary deletions inside a fiber or non-pagewise repairs.

Use the same notations with D=e−5n. Both orders have triangle degree sum ≤32. For C∈[0,10], the previous local inequality with `2max(0,s)≥(C/5)s` implies D≤C. At n=29 this excludes e=153; at e=150 equality would be necessary (D=C=5), forcing P=5 and s=5h+P−T=0, since C/5 is strictly between 0 and 2. But h≤P=5 and T=50, a contradiction. So F₁(29)≤147. At n=30 the initial degree-sum bound gives e≤159; D≤C eliminates 159 and leaves ≤156.

Write each fiber as 2+x_v. At 29 sites there are four surplus units, at 30 there are two. On each old triangle the baseline and first-order score are 12+2Σx. If all three fibers have size at least three, the only local types possible with up to four units are 333 and 334, with values 21 and 25 from the [local table](https://github.com/eliottcassidy2000/math/blob/a1ce39b2230d089c33d0362d560f27487200c716/research/erdos600_unequal_page_lift_969_edges_at_order_81_20261214.md). Otherwise use the [arbitrary two-site formula](https://github.com/eliottcassidy2000/math/blob/b98cd6b5d900a2ddb2f08e1b23c7630b5434e743/research/hardy_erdos600_exact_two_site_fiber_cap_two_all_aspect_ratios_20261214.md). In both situations the excess over the first order is at most Σ x_i x_j plus the 233 indicator. Across all pages it is ≤8 with four units: for four distinct single units the induced graph has ≤4 edges (five edges on four vertices would repeat a page), and the indicator bonus is also ≤4. For unit patterns (2,1,1),(2,2),(3,1),(4), the respective excess bounds are 6,4,3,0. With two units the excess is ≤2. Thus the score is bounded by 4e+Σ x_v d(v)+8 or +2.

For either base the degree-square budget gives Q=16T−25n−10D with Σx²≤Q, where here the squared x are the **degree charges** d(v)/2−5, rather than the surplus copies. Negative charge L≤floor((Q−D)/2). Every degree is at most `min(n−1, 10+2 min(floor(sqrt Q),floor((C+L)/9)))`. It follows by the tiny loop below that order 30 never exceeds 650 and order 29 can only reach its putative 652 bound at e=147, with four separate surplus units each at degree 14, and a full excess of eight.

In that last case the four large degree charges use at least four excess positive units. The inequality Q≥D+2L+2R (R counts those units) and Q=39,D=2 give L≤14. On every degree-14 vertex the neighborhood inequality demands L≥18−C=14, so L=14; moreover every negative charge must be −1, since a nonunit costs at least two further squares and the remaining square slack is only one. Thus every degree-14 vertex is joined to the *same* fourteen negative vertices (and nobody else). Their links are all the same seven-edge matching, which would repeat a page as soon as two such vertices exist. This eliminates 652. If a surplus is spent at a smaller degree it loses at least two, and the other unit patterns lose at least two in the excess, so the asserted 650 follows.

```javascript
for(const [n,E,k,extra,cap] of [[29,147,4,8,648],[30,156,2,2,650]]){
 for(let e=0;e<=E;e+=3){
  if(n===29&&e===147)continue;
  const T=e/3,D=e-5*n,C=T-45,Q=16*T-25*n-10*D;
  if(Q<0)continue;
  const L=Math.floor((Q-D)/2);if(L<Math.max(0,-D))continue;
  const d=Math.min(n-1,10+2*Math.min(Math.floor(Math.sqrt(Q)),Math.floor((C+L)/9)));
  if(4*e+k*d+extra>cap)throw Error([n,e,d]);
 }
}
```
