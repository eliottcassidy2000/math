# Exact union sizes for arbitrarily many one-row/one-column omissions

The [three-link union gap](https://github.com/eliottcassidy2000/math/blob/5bd86e15b2708b90420480b957a0866379d519ac/research/ramanujan-erdos600-three-link-union-gap-and-exact-exterior-hole-flow.md) shows why pairwise reuse is not the same as a joint physical witness. For any number of full rectangles with just one omitted row and one omitted column, there is an exact union law with no higher enumeration.

On an n×m board, link i occupies (R minus r_i) × (C minus c_i). Draw the distinct omitted pairs (r_i,c_i) as edges of a bipartite graph G; repeated links do not affect the union. A cell (r,c) is missed exactly if the row vertex r and column vertex c cover every edge of G. For a nonempty link family the exact numbers of missed cells are as follows:
- One distinct omitted pair: n+m−1.
- At least two distinct pairs forming a star: m if their common vertex is a row, n if it is a column.
- Exactly two distinct disjoint pairs: 2.
- Any other configuration: 1 if G has an opposite-shore two-vertex cover, otherwise 0.

To prove the last two cases, a nonstar bipartite graph has two disjoint edges (r₁,c₁),(r₂,c₂). The only candidates are the crossed cells (r₁,c₂),(r₂,c₁). If both cover every edge, every omitted pair lies in the intersection of these two crosses. That intersection consists precisely of the two original disjoint edges. Hence a third distinct omission rules out one of the two candidates, and the remaining test is exactly the stated cover. The star cases follow by checking the common vertex directly.

In particular if there are k≥3 links with distinct omitted rows, the miss count is k-independent except for n: it is n when all omitted columns coincide, 1 when all but one coincide and the last differs, and 0 otherwise. This recovers the 3×m union sizes 3m−3, 3m−1 and 3m. For partially filled cap-two links, the same computation gives the exact number of cells outside their *footprint union*, available as exterior-hole reserves before testing supported-edge flows. It does not assert that every footprint can be filled by a valid link.

The useful shared-state distinction is the same as in the [Pell separator join](https://github.com/eliottcassidy2000/math/blob/9eea732e7156c29d07722866a385f3e02186ab9b/research/collatz-common-exponent-shared-digit-tree-and-cycle-tests.md): a pairwise escape location is not a common location. Here fixing two disjoint omissions leaves exactly two candidate common witnesses, and every further constraint acts on that same two-element set.
