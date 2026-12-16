# Signed route conservation at the 77-line Moore trade boundary

This refines the [38-by-39 trade screen](https://github.com/eliottcassidy2000/math/blob/78abf9efbec6bd27b23c0a9d857f472065485bcb/research/moore57-77-line-trade-two-disjoint-neighbor-banks.md). It concerns two different hypothetical Moore-57 completions on the same named edge grid, not existence of either one.

## The gained-minus-lost matrix has a symmetric spectrum

Write H,H′ for the two grid adjacencies, and D=H′−H, with sign + on gains and − on losses. The row/column-constant space is common to both and D vanishes on it: there is exactly one neighbor in each other row and in each other column. On the real subspace of zero row and column sums, each H satisfies H²+H=56I. With T=H+H′+I this gives
\[
 DT+TD=0,\qquad T^2+D^2=225I.
\]
For an eigenvector of D of eigenvalue λ with |λ|<15, T carries its eigenspace isomorphically onto that for −λ, since T²=(225−λ²)I there. The remaining ±15 multiplicities agree as well, because D has zero trace. Thus odd traces vanish, the nonzero rank is even, and all singular values are at most 15. In a surviving 77-line candidate with n≥1410 changed cells and gain degree s_v≥25, tr D²=2Σs_v≥70,500. So the trade rank is at least 314.

In particular the number of mixed triangles with two gained and one lost edge equals the number with two lost and one gained. No monochromatic triangle is allowed. Equivalently, a gained edge whose old two-step route uses only lost edges must be balanced in the total by a lost edge whose new route uses only gained edges. The diagonals are not asserted to balance vertex by vertex.

There is a second exact read, which distinguishes the signed pentagon census. Give a cycle the product of its edge signs and let C₅^± denote the signed sum of simple unoriented pentagons. If τ is a triangle of the signed difference support, then
\[
 C_5^{\pm}=-2\sum_{\tau}\mathrm{sign}(\tau)\sum_{v\in\tau}s_v .
\]
Indeed a closed length-five walk is a simple pentagon or a triangle with a backtrack. For each triangle there are 30 length-five walks supported on the triangle alone (the trace of its unsigned 3-by-3 adjacency to the fifth power), with sign equal to that triangle's sign. Each additional edge incident to a triangle vertex contributes another ten oriented rooted walks, with the same sign. The number of additional edges at v is 2s_v−2. Divide the resulting formula for tr D⁵=0 by ten, then use the signed triangle sum zero. A walk may have chords in the ambient support; the classification counts its traversed edges, so chords do not affect it.

## At a minimum-gain center, the two witness banks agree almost everywhere

For the remaining 38-by-39 profile the static rectangle has 18·17=306 positions and a minimum center x has 25 gained neighbors and 25 lost neighbors, in disjoint sets. Each of those 50 neighbors has at least 12 static-rectangle neighbors, and x itself has at least 5, by the [reciprocal witness bounds](https://github.com/eliottcassidy2000/math/blob/78abf9efbec6bd27b23c0a9d857f472065485bcb/research/moore57-77-line-trade-two-disjoint-neighbor-banks.md). For any named static cell z the column H_z=H′_z is unchanged, and subtracting the common two-step equation gives D H_z=0. Consequently z sees one gained neighbor of x iff it sees one lost neighbor. Each of these multiplicities is at most one by the absence of squares in the appropriate completion. Moreover no witness is adjacent directly to x, by the absence of triangles.

Thus the witness set is **the same named set of 300 or 301 cells** for both colors. When it has 300, every one of the 50 neighbors has exactly 12 direct contacts in the rectangle. When it has 301, there is exactly one neighbor with 13 contacts on each side, all others having 12, and x has exactly five direct contacts. Beyond the witnesses and x's direct contacts, **at most one** static rectangle address remains. Each witness pairs a gained neighbor with a lost neighbor. The pairs are distinct (two different witnesses would give a square in both completions, since all their incidences are unchanged) and no paired neighbors share a row or column (they would already share the corresponding boundary neighbor). This gives a named 25-by-25 simple bipartite witness graph, 12-regular except for the possible one degree-13 vertex on each side. The packing is more restrictive than the unsigned witness totals, but no contradiction to the 38-by-39 boundary is claimed.
