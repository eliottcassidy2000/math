# The saturated 30-core chart has 30 named neutral bridges and at most 10 sign-crossing edges

**Conditional; no bank excess.** Continue the [positive-core exclusion of sizes 28 and 29](https://github.com/eliottcassidy2000/math/blob/4a744d8fc2a4765f6429565f8f113e9d9cb29014/research/moore57-core28-excluded-by-positive-radius.md). Suppose there is a 397-coclique in the Moore edge grid, its negative support has 30 cells, and neither head bank has positive excess. This does not exclude that branch or the branches without a weight-two positive site.

Write H for grid adjacency. Set g to the defect, extended by zero on the coclique S, and t(v) to the number of dirty heads (each has defect one). The equation everywhere on the grid is
```
Hg = 3 + 7g - t.
```
To include vertices of S, in the full graph put s=1_S and x=8·1−As−8s. The identities A²+A=56I+J, A1=57·1 and Js=397·1 give Ax=3·1+7x. Restricting to the grid subtracts the two head defects. In particular the formula is also valid on a neutral vertex lying in S.

The positive support P has unique weight-two vertex z and 105 weight-one vertices. At z and its 15 positive neighbors A, the positive radius-two bound in the cited paper is saturated: each a in A has six further positive neighbors, z's positive radius-two ball exhausts P, and z and A all have t=2 and no negative neighbors. The six-element leaf blocks at A partition the other 90 positive vertices. Every positive vertex outside z differs from z on both axes. The head equation on the dirty row or column of z requires total signed grid defect 2 on that line. Since z contributes 2, neither of its lines contains any negative site, either.

## The neutral first shell labels the entire negative support

The other 40 grid neighbors of z are neutral. If a neutral neighbor had a positive neighbor other than z, that would provide a second short path from z to a member of P, where the first short path already lies in P. At such a neutral site w, let n(w) count its negative neighbors. The exact law is then
```
2 - n(w) = 3 - t(w),   hence n(w) = t(w) - 1.
```
There is no t=0 neighbor; a t=1 neighbor has none and a t=2 neighbor has one. Every negative site differs from z on both axes, so it has a unique grid two-path from z. Its middle vertex must be neutral, since A has no negative neighbor. This gives a bijection between the 30 negative sites and the 30 doubly dirty neutral neighbors of z. The other ten neutral neighbors have one dirty head. Indeed the full grid neighbor list at z uses each other row and each other column once, so those ten single-dirty neighbors consume the five clean rows and five clean columns without overlapping.

Each positive-negative edge is from one of the 90 leaves to a negative site. It closes a unique five-cycle through z containing the corresponding positive parent and named neutral bridge. A negative site cannot attach to two leaves of the same positive parent, by the four-cycle rule.

## First bound: thirteen crossings by degree

Every clean line contains exactly five negative sites. The head equation gives at least five. Six would have disjoint negative-core closed neighborhoods, each of size at least five; at least one of the six must lie outside the clean rectangle since only five cells on that line lie inside. That vertex has negative-core degree at least five, so six closed neighborhoods would use at least 31 sites.

At a negative site v, put k(v)=number of positive neighbors. These neighbors all have weight one, since z has none. Its induced negative-core degree is exactly 4+t(v)+k(v). At least 8−4t(v) other negative sites share a clean axis with v, so at most 21+4t(v) negative sites are available within one or two grid steps in the negative core. The degree sum over its negative neighbors is bounded by this number. Each such degree is at least four; consequently k(v) cannot exceed one. If k(v)=1, the neighbor degree sum starts at 20+4t(v), leaving only one unit. Thus at least 4+t(v) of its negative neighbors are interior (t=0) and not adjacent to P (k=0).

Let X be the negative sites with k=1, with x=|X|. If the clean rectangle has h holes, 25−h negative sites are interior. The exterior has h row wings and h column wings of t=1 and 5−h doubly dirty cells. If x_ext of X lie outside, the uncharged interior vertices can take at most four edges apiece from X. Thus
```
4x + sum_{v in X} t(v) <= 4(25 - h - x + x_ext).
8x <= 100 - 4h + sum_{v in X exterior} (4-t(v))
   <= 100 - 4h + 6h + 2(5-h) = 110.
```
So x≤13. This counts actual sign-crossing edges, not just branch directions. On X the induced negative graph is a matching plus isolates, another consequence of the one-unit allowance.

## Pair packing improves thirteen to eleven

Let I be the interior negative sites not in X, and e be the exterior negative sites not in X. Thus |I|=30−x−e. The total t-weight of all exterior negatives is 10. The total number F of X–I edges is at least 4x+10−2e. For each i in I let d_i be its number of X-neighbors. Since 0≤d_i≤4, we have binom(d_i,2)≥3d_i−6. By absence of four-cycles, a pair of X vertices can have at most one common neighbor in I; a same-line pair cannot have even one. Hence
```
binom(x,2) >= sum_{i in I} binom(d_i,2)
           >= 3F - 6|I| >= 18x - 150.
```
At x=13 this says 78≥84. At x=12 all inequalities must be equalities (66=66). Therefore no pair in X shares a row or column, and every exterior non-X cell has t=2 (otherwise the edge lower bound would be strict). In particular all h row wings and all h column wings lie in X and occupy h clean rows and h clean columns. At most 5−h of the remaining X sites can lie in the rectangle, and there are at most 5−h doubly dirty cells. This gives x≤2h+(5−h)+(5−h)=10, contradicting x=12. Thus **x≤11**. More generally if m is the number of wings outside X, then at x=11 the number of same-line pairs in X plus 3m is at most seven.

A positive leaf cannot meet more than two negatives: every other negative neighbor of that leaf, besides a chosen x in X, furnishes another distinct allowable two-step destination from x not already reached in the induced negative core. That core leaves x at most one such slot. When two negatives share the positive leaf, neither can spend its only spare unit on a nontrivial t+k neighbor inside the negative core.

## Clean-line parity sharpens the bound to ten

There are exactly five negative cells on each clean line, as proved above. Its signed sum must be −5, so it contains no positive cells at all. In particular every positive leaf has two dirty heads, and its degree in the induced leaf graph is 7 plus its number of negative neighbors. This gives 315+x/2 edges in the leaf graph, so x is even. With x≤11 from pair packing, **x≤10**. The leaf edges are exactly the positive five-cycles through z (315–320), and the x crossing edges give a separate family of at most ten five-cycles through the neutral bridges.

The same head equation gives a compact coordinate-only footprint for P. Its root z is an isolated edge of the bipartite row–column incidence graph for positive cells. The 105 other positives are on the remaining 50 dirty rows and 50 dirty columns, with degree 2 plus the number of negative cells on each such line. This bipartite positive footprint has minimum degree two and exactly five excess degrees on each side. The footprint, which does not yet say where its leaves lie in the fifteen positive branches, is independent of the number of holes in the clean square.

The proofs depend on the unique weight-two root and do not extend unchanged to the bank-excess size-30 or size-31 profiles.
