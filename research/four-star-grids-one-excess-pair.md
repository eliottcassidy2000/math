# One excess contact in the four-column star-grid model

Take m≥4 labeled rows, each with four labeled vertices forming an internal 3-leaf star. Require triangle-freeness and that every two-row grid is hit: equivalently for these stars, every 2-by-2 cross rectangle on leaf pairs contains an edge. All cross row pairs have their minimum three edges except one pair with four edges. Extend the [all-minimum dihedral classification](https://github.com/eliottcassidy2000/each-problem/commit/53720063131fd9a831ca271487fcd4bc5de32826).

**Result.** The total labeled count is
```text
binom(m,2) · 4^m · 6^(m−1) · [(m−1)! + 12(m−2)!].
```
The first term adds a center-center edge to a minimum board. The second has four leaf edges on the exceptional pair. Those four edges induce either P5 plus an isolated leaf, or disjoint P4 and P2, with six choices each per surviving normalization. At m=4 the total is 9,953,280. There are at least three distinct ordinary graph types, detected by degree multisets; the theorem does not identify the full ordinary isomorphism classes or their automorphism groups.

## Proof

Three cross edges must be leaf edges, since each leaf edge hits four of nine rectangles. They must form a perfect matching: an untouched leaf together with an appropriately chosen second leaf would otherwise have only one incident cross contact in total, so an opposite leaf pair can avoid it. Thus if the four-edge pair includes any center contact it includes exactly three leaf contacts forming a matching. A center-to-leaf contact then forms a triangle via the target leaf's matched neighbor in the center's row. A center-to-center edge is allowed: every other cross contact is leaf-to-leaf, and the two centers have no common neighbor. This gives precisely the all-minimum boards with one chosen center-center addition.

For four leaf contacts on a designated pair a,b, pick a root row 0 outside that pair. Normalize the m−1 perfect matchings from the root to identity, with leaves named by F3. All other nonexceptional matchings must avoid the identity (triangle through the root), hence translate by 1 or −1. Their orientations form a partially specified tournament on the nonroot rows with just a,b missing; directed triangles on established edges are prohibited by the gain test. The leaf contacts on a,b avoid their identity matching, leaving the six off-diagonal positions, a 6-cycle. For any other nonroot row c, the 2-edge route a→c→b forbids a whole matching on a,b. If its gain is nonzero, it forbids three of the six available contacts, so four cannot remain. Thus a and b have the same orientation relative to each other row. Those other rows form a transitive order, and the common orientation of a,b places them in the same gap of that order: a contrary pair would form a directed triangle with either a or b. There are (m−3)! orders and m−2 gaps. Conversely every such pattern forbids only identity on a,b and has no triangle elsewhere.

Of the six allowed edges on a,b remove two. Each 2-by-2 rectangle has at least two available edges; it becomes empty precisely if it has exactly two and both were removed. Such a rectangle uses the same two labels on both sides and its two edges are opposite on the 6-cycle. Thus 15−3=12 removals work. The six adjacent pairs removed leave P5 plus a singleton; the six remaining nonopposite nonadjacent pairs leave P4 plus P2. Multiply by the 6^(m−1) independent root matchings, 4^m center placements and binom(m,2) choices of a,b. For m=4 the degree multiplicities (numbers at degrees 3,4,5) are respectively (2,14,0), (5,8,3), (4,10,2); these prove that forgetting the row labels still leaves three distinguishable shapes.

Independent finite replay for fixed centers and a designated pair at m=4: normalize the three root matchings to identity, try the four orientations of the two other matched pairs, and try all 1820 four-subsets of the 16 possible exceptional contacts. Direct checks of triangles and all nine rectangles leave respectively 6 center-center, 12 leaf path-plus-singleton and 12 leaf two-path boards, matching the formulas. No claim is made for variable column width or the ordinal Erdős problem.

## Ordinary isomorphism census at four rows

The 30 normalized survivors give precisely four ordinary graph isomorphism classes. This extra finite classification forgets the row labels entirely. Index rows 0–3, leaves 0–2, centers 3, fixing the defect at rows 1,2. Let s and q be the gains from rows 1,2 respectively to row 3, and encode the exceptional contacts in bits 4i+j. Representatives are:

| (s,q,mask) | Normalized boards in class | Ordinary automorphism order |
|---|---:|---:|
| (1,1,86) | 12 | 2 |
| (1,1,326) | 12 | 2 |
| (1,1,33090) | 4 | 6 |
| (1,2,33090) | 2 | 12 |

The replay jointly refines vertex colors by degree and the multiset of neighbor colors in the two compared graphs. It then recursively assigns an unmapped vertex to an unused vertex of equal color and with matching adjacency to all image vertices so far, branching on the vertex with the fewest legal images. A complete assignment is recorded as an isomorphism. For automorphism counts, keep every complete assignment from a representative to itself. Thus even the two center-edge graphs with equal degree multiset are intrinsically distinct.
