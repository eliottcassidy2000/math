# Equality in the wide-omission three-pair gap is two rectangles (unequal caps)

Use the [sharp three-pair gap](https://github.com/eliottcassidy2000/math/blob/0b80b06763dbf1d264ac0badd81858f8aaece484/research/erdos600-wide-omitted-crosses-sharp-three-pair-gap.md): after stripping common omitted rows and columns, at least three distinct omitted pairs of size at most (u,v) leave at most 2uv−min(u,v) residual uncovered cells.

**Equality classification.** Suppose 1≤u<v and v≥3. At equality the residual uncovered graph, after ignoring isolated vertices, is exactly disjoint K_(u,v) and K_(u,v−1). Its two active row sets are disjoint u-sets. This does not assert a solution to the geometric link-filling problem in Erdős #600. The transpose gives the corresponding statement when the smaller cap is on columns.

## Proof

Write H for the residual uncovered bipartite graph and (A,B) for an omitted pair, which is a vertex cover of H. There are no common omitted rows or columns. Individual degrees are at most v on rows and u on columns: for each vertex one of the covers omits it, so its neighbors must then lie in the opposite chosen set. The deficit is d=2uv−|E(H)|=u. Since v>u, every A has exactly u elements; an unused row slot alone costs v. If |B|=v−1, pad it to v with a fresh private isolated column. This is only bookkeeping: covers and the empty common-column intersection are preserved. More than one missing column would already cost 2u.

For two padded covers let x=|A−A'|, y=|B−B'|. The [named-overlap inequality](https://github.com/eliottcassidy2000/math/blob/0b80b06763dbf1d264ac0badd81858f8aaece484/research/erdos600-wide-omitted-crosses-sharp-three-pair-gap.md) gives
```
u >= x(v−y)+y(u−x).
```
If 0<x<u the right side is at least v, impossible. Thus distinct row sets are disjoint; for such a pair x=u and y≥v−1, meaning its column sets intersect in at most one element.

There are exactly two row sets. One is impossible since all rows in it would have been stripped. If there were three, take one cover of each. Any edge has its row in at most one of their row sets, so its column belongs to at least two of the chosen column sets. Their pairwise intersections have total size at most three. Hence H has at most 3u edges, strictly less than 2uv−u for v≥3. Call the two row sets A,A'.

**Case 1: some opposite-row covers have disjoint B,B'.** Their residual graph is contained in A×B' and A'×B. There is at least one third distinct padded cover. It repeats one of the row sets, so, say, A has two distinct column choices. Then N_H(A') must be in their intersection and omits at least one column of B; all u cells of that column in A'×B are missing. The deficit is exactly u, so those are the only missing cells.

**Case 2: chosen opposite-row covers meet in one column c.** Their only possible edges are in A×(B'−{c}), A'×(B−{c}), or incident with c. The two rectangles have combined size 2u(v−1); the remaining column has degree at most u. Equality forces both rectangles full and c to have degree u. Some omitted pair excludes c, since c survived stripping common columns (it is not a private dummy). Its row set must then contain every neighbor of c. It is either A or A' and has size u, so the degree-u column completes exactly one rectangle.

Both cases give the claimed graph. Conversely the original one-column swap realizes this graph. With the same number of holes and u<v, arbitrary nonrectangular near-extremizers are therefore not an extra case at the sharp three-pair threshold.

## A consequence for how many different pairs can tie

When isolated vertices are forbidden in the omission sets themselves, equality allows at most v+2 distinct pairs, and this is sharp. Name the two rectangles A×D (|D|=v) and A'×D' (|D'|=v−1). The cover with row set A' must choose exactly D; the cover with row set A must contain D' and can either stop there or add one of the v columns of D. These choices all have the prescribed caps; taken together their row and column intersections are empty. If isolated columns are allowed in the lists, the number can instead grow without bound by choosing different unused columns as the spare slot. This explains why the number of omission pairs alone need not improve the sharp footprint bound.

The useful transfer from the [named crown deficit ledger](https://github.com/eliottcassidy2000/math/blob/f3c847ab11b546c293a179300cf17b8e40e949ea/research/gilbreath-thirteen-wheel-capacity-195-named-deficit-ledger.md) is retaining the *same sets* at equality, rather than only their sizes. The [common-input Gilbreath check](https://github.com/eliottcassidy2000/math/blob/3ef597c510837950f2734324bc508786f252a625/research/gilbreath-shared-mod3-mod5-top-cones-through-199999.md) likewise distinguishes genuine common witnesses from choices of unused labels. Here the distinction is literally a count of active versus isolated columns.
