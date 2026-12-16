# A near-perfect matching budget cannot fill the marked 130-edge board

On an isolated (16,17,29) page of the fixed cap-two order-62 lift, mark the smaller bipartite board with x=130 edges and a largest-hole reference link of type (9,9,9), hence 72 holes in that link. The shared reserve calculation gives at least eight holes in every row and every column of this board for any putative page with more than 648 edges. This particular final record cannot beat 648. The argument below does not count the remaining records or solve [Erdős #600](https://www.erdosproblems.com/600).

## All but at most two head links would be induced nine-matchings

For a head link write (u,v,e) for its two side sizes and edge count. Let S=sum e over all 29 links. By the two-triangle cap S≤260. The page has 130+sum(u+v) edges, and each retained link has minimum degree at least one, so u+v≤2e. Beating 648 requires sum(u+v)≥519 and forces S=260 and total defect sum(2e−u−v)≤1. In particular each link has individual defect at most one.

Any link at defect at most one with e edges has u≤e, v≤e and u+v≥2e−1, so its sides are (e,e) or (e,e−1) in one order. Its hole count is at least e(e−2). If e≥10 then this is at least 80, larger than the marked largest-hole count 72. Thus e≤9. The total S=260 is one less than 29·9, so exactly one link has eight edges and every other link has nine edges. At most one has positive defect. Consequently at least 27 head links would be induced nine-edge matchings.

## At most twenty nine-matchings survive on this board

The eight-hole reserve means row degrees ≤9 and column degrees ≤8. Their total deficits against those degree caps are 16·9−130=14 and 17·8−130=6. Fix one induced nine-matching A on nine rows and nine columns. In its 7×9 cross rectangle (outside rows, inside columns), the number of holes is at most 6: each selected column already has exactly one edge on A's rows, so every hole in the cross rectangle is a column degree deficit. Similarly the 9×8 cross rectangle has at most 14 holes. These statements use the same selected rows and columns of A.

For another induced nine-matching B let r,s count its row and column overlaps with A. The shared 2×1-or-larger intersection of their selected supports is a real subboard. If they share no actual edge, r+s≤9: among A's nine matched edges, the rows common with B and the columns common with B must hit disjoint lists of matched edges. Also r≥2 and s≥1 by the board sizes.

B's rows outside A and columns inside A give (9−r)s cells in A's first cross rectangle, at most min(9−r,s) of them actual edges. Its other cross rectangle similarly forces r(9−s)−min(r,9−s) holes in A's second cross rectangle. Thus r,s satisfy
```
(9−r)s−min(9−r,s) ≤ 6,
r(9−s)−min(r,9−s) ≤ 14.
```
Under r≥2,s≥1,r+s≤9 the only pair is (2,1), by the 36 integer possibilities. Every B sharing no actual edge with A therefore contains all seven of A's outside rows and all eight of A's outside columns. Any two of those B links share at least seven rows and eight columns, and hence share at least one actual edge by the same matching count. A pairwise edge-sharing family of nine-matchings has size at most ten: an actual edge can be shared with at most one other head link, so each link can meet at most nine others in actual edges. There are at most nine B sharing edges with A itself, hence at most 1+9+10=20 nine-matchings on the page. This contradicts the required 27.

## Small replay and scope

Compute the reserves with the [common integer-price verifier](https://github.com/eliottcassidy2000/math/blob/3e303fea6c96feb1a354ef672292cb3fb9628ff1/research/erdos600-order62-size30-minimum-hole-reserve-replay.js) through F and call deriveMin(w,dual(w,648,true)) at w=[16,17,29,130,9,9,9,72]; the resulting reserve vector is [8,8]. The ordinary reserve re-pricing only yields 650 at this record. The proof above uses the actual simultaneous cross rectangles and improves that result to a strict exclusion at 648 without counting their internal layouts.

The [general omitted-cross law](https://github.com/eliottcassidy2000/math/blob/8d6d8edeccf3879dcd7a3e6adaf1858ff8d6ed12/research/erdos600-omitted-crosses-arbitrary-link-union-law.md) suggests naming opposite-shore overlap before charging capacity. The [same-board reserve reduction](https://github.com/eliottcassidy2000/math/blob/05832cc8477721168c832a1bd6642d27074eaa4a/research/ramanujan-erdos600-size29-isolated-pages-through-14.md) yields the two degree deficits, but their implication for the cohort of edge-disjoint neighbors only appears after the marked nine-matching is kept fixed.
