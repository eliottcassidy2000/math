# Full-cube mixed open/closed routing: dimensions five through seven and the first marks at Hamming lengths

Extends [Euler's four-independent-shore obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/df4036352967ec10ae3c6e36d45d93d2d661f565/sources/split-witt-four-independent-shores-two-mark-incompatibility.md). In one free syndrome cube of dimension d, an unmarked neighbor consumes the open unit neighborhood of its center, a marked neighbor consumes the closed neighborhood. Let h be the number of marked centers and P the total number of centers.

1. In dimensions d=5,6,7 the exact possible upper totals are 4,8,16 respectively, independently of h as long as 0<=h<=that total. Thus the full-cube maximum *additional unmarked* count is 4−h, 8−h, or 16−h.
2. At any power-of-two dimension d>=4, put N=2^(d−1)/d. The exact upper totals for h=0,1,2 are 2N,2N−1,2N−2. More generally if either parity class of centers is full (N centers), the exact total is at most 2N−h, and this is attainable for every h<=N.

The two claims concern full free cubes. Forbidden syndrome points can only lower these totals, and are not classified here.

## The parity-contact matching

With any valid packing, each parity class of centers has internal distance at least four: distance two would give a common open neighbor. Two opposite-parity centers may sit at distance one if and only if neither is marked; at other opposite-parity distances (at least three) their open neighborhoods and possible marks do not intersect. The distance-one graph on selected centers is a matching. Indeed a center cannot have two selected neighbors of the opposite parity, since two such neighbors would be at distance two. Thus for a selected center set with P vertices and M distance-one contacts, **exactly P−2M centers are markable**, with any subset of them legal. In particular one should count the uncontrolled parity-contact matching, not all 1-step relations between available locations.

## Dimensions 5, 6, 7

Inside either parity face translate one selected center to zero. All other centers have even weight at least four.
* For d=5 they must all have weight four. Two distinct weight-four words have distance two, so a parity face has at most two centers including zero.
* For d=6 a weight-six word rules out all weight-four words. Otherwise the complements of weight-four supports are two-sets, pairwise disjoint by distance at least four, so there are at most three. A parity face has at most four centers.
* For d=7, if weight six is absent, complements of the weight-four supports are three-sets with intersection at most one. They use disjoint sets of unordered pairs, so there are at most 21/3=7. If a weight-six word occurs, it is unique, and every weight-four support contains its one omitted coordinate (otherwise the distance is two). Remove that coordinate from the weight-four supports to obtain three-sets on six points with pairwise intersection at most one. At most five such supports exist by pair counting, so even in this branch the total is at most eight.

Thus the two parity bounds sum to the claimed totals. They can all be attained with every center marked. In dimension five use 00000,11100,10011,01111, with minimum distance three. In dimensions six and seven use the nullspace of a three-row binary matrix with six or seven distinct nonzero columns (choose the columns to span): dimension three or four, minimum distance at least three. Such closed neighborhoods are pairwise disjoint. Unmark any desired centers without changing their positions.

## Power-of-two length and a saturated parity class

Every center's d open neighbors are in the opposite face, so at most N centers can occur on either face. If one face has N centers, their open neighborhoods partition the entire opposite face. Consequently every selected center on the opposite face has exactly one distance-one contact, while exactly N minus its size of the full face's centers are unmatched. Thus **all** possible marks are on the full face and their number is at most the opposite deficit.

For existence, index coordinates by x in F2^j with d=2^j, and take the binary code with check columns (1,x). It has N codewords of even parity and minimum distance at least four. Its odd translate by a unit vector is another internally valid open packing. Their distance-one contacts form a perfect matching because the open neighborhoods on each side partition the opposite cube face. Remove h designated vertices from the odd translate, and mark their h former partners on the even face. This gives 2N−h centers. For h=0 and 1 the full-face bound already gives optimality; for h=2 any total greater than 2N−2 would force a full face by the two individual capacity bounds, impossible with two marks. This proves the exact first part of the mixed frontier. It leaves cases with both faces deficient and at least three marks for further work.

## Archived comparison ports

* [Four-sparse extended Hamming with one missing label](https://github.com/eliottcassidy2000/math/commit/103ec0ab573ae2329763ffab3d3acb60b7345eea): the affine check labels supply the same extended code at the saturation end, but the mixed frontend has named missing partners.
* [Dodecahedral face parity](https://github.com/eliottcassidy2000/math/commit/3fabda3040b7e13dd3f03104d223459a472a2b18): checking the parity face separately isolates what raw volume does not see.
* [Glued chessboard boundary atlas](https://github.com/eliottcassidy2000/math/commit/b06ecb3c23ba987d108613118ed0269dc80f8679): contacts after gluing are edge data, not just cell counts. Here the open-ball contacts form a literal matching, which is why a saturated face sees each missing partner once.

These are local common-neighbor syndrome packings, not exact budgets for arbitrary determinant-feedback branches.
