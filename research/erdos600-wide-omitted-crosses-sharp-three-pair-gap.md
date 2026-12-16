# A sharp three-pair gap for wide omitted crosses

In the [wide-omission model](https://github.com/eliottcassidy2000/math/blob/f5401d985058b8172b1e9312f1efaa81efb3502a/research/erdos600-wide-omitted-crosses-sharp-residual-bound.md), strip all rows and columns omitted by every footprint. Let u,v>0 be the maximum remaining omission sizes. **Three distinct stripped omission pairs force at most 2uv−min(u,v) uncovered cells**, and this bound is sharp.

Draw the uncovered cells as a bipartite graph H. Its row degrees are at most v and its column degrees at most u, and each omission pair (A,B) covers its edges. Write d=2uv−|E(H)|. Assume d<min(u,v); then all these covers have sizes (u,v), since losing a row or column slot alone would cost at least min(u,v). For a cover the deficit is exactly
```
d = sum_{r in A}(v−deg r) + sum_{c in B}(u−deg c) + e_H(A,B).
```
Compare a second cover (A',B'), and let x=|A minus A'|, y=|B minus B'|. Rows in A minus A' have all neighbors in B'. Counting their degree deficit and their edges to B intersect B' costs at least x(v−y). Columns in B minus B' similarly cost at least y(u−x). The inside edges charged in these two estimates lie in disjoint blocks, respectively (A minus A')×(B intersect B') and (A intersect A')×(B minus B'). Hence
```
d >= x(v−y) + y(u−x).
```
If x=0 or x=u, this is at least min(u,v) except at (x,y)=(0,0),(u,v). For 0<x<u it is at least (v−y)+y=v. Distinct cover pairs therefore must be disjoint on both shores. Three disjoint covers cannot all cover a nonempty edge, since it has only two endpoints. Our bound on d makes H nonempty, a contradiction.

For sharpness, choose disjoint u-sets A,A' of rows and disjoint v-sets B,B' of columns. The pairs (A,B),(A',B') leave the two crossed rectangles. If u≤v add (A,B*) with B* made by replacing one column of B by a column of B'. This removes exactly u holes, with no common strips. If v≤u transpose the construction. The quantitative inequality also bounds named pair overlaps before any cap-two filling flows; it does not establish that those geometric links can be filled.
