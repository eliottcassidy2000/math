# Odd-by-odd boards at the exact line-plus-report budget

Complete [Gauss's even-rectangle result](https://github.com/eliottcassidy2000/math/commit/40e30716f2b5a3590c4c57736e3cf493ef14b358). For every odd m,n>=3, the minimum number of distinct opposite-observer quartet reads that recover the surviving cross-cut modulo complement after deleting any one row or column and any one remaining report is \((3mn+1)/2\).

As in the even case, each physical quartet is a same-row or same-column comparison and hence an edge of a read graph. The condition is that after deleting a line the graph on the surviving cells be connected and bridgeless. Each cell needs degree at least three: deleting the other line through a neighbor would otherwise leave the cell isolated or with just one erasable edge. This gives the lower bound.

## Construction with one genuine extra degree

Transpose so n>=7, except on the three small shapes below. On row indices \(\mathbb Z/m\), take three near-perfect matchings \(F_a\), \(a=0,1,2\): match x with \(2a-x\), leaving a unmatched. Think of these as perfect matchings on \(m+1\) vertices by connecting a to the additional vertex infinity. Any two of the perfect matchings form a Hamilton cycle: a component avoiding infinity would be invariant under translation by \(2(a-b)\), a unit modulo the odd m, hence contain every finite vertex, a contradiction. The edges are distinct across matching types.

Their union \(G\) is 3-vertex-connected. Deleting one vertex from any pair cycle leaves a spanning path. If deleting u,v disconnects G, they cannot be adjacent in any pair cycle (then its remainder is a spanning path). A pair cycle minus u,v consists of two paths, one in each component. Thus at u the two incident edges of that pair must lead into different components. All three color pairs would require their two colors to lead into different sides, impossible with two sides. In particular \(G-\infty\) is connected and bridgeless and \(G-\{\infty,u\}\) is connected.

Place a horizontal cycle in every row. Assign the three types to columns in a cyclic word with no adjacent equal letters, with two positive even multiplicities and one odd multiplicity at least three. For length 7 use 0120212; for length 9 use 012010202. Any larger odd length follows by inserting 0101 between the initial 2 and the next 0, repeatedly. Use \(F_a\) in columns of type a. For each type pair the holes in its unmatched row by extra horizontal edges; leave one type-2 hole out and connect it to another row with an extra vertical edge in its column. Pairing any two columns of the same type is nonadjacent on the row cycle, so every added edge is distinct. Each cell has degree three except the recipient of the extra vertical edge, which has degree four. This pays exactly the required budget.

## Why every line survives one further erasure

**Row loss.** The remaining row cycles are internally connected even if a horizontal read is erased. The vertical quotient contains \(G-\{\infty,u\}\), with each matching type represented at least twice. Deleting a vertical read leaves at least one whole copy of every type. Therefore the quotient stays connected.

**Column loss.** Every horizontal cycle becomes a path. For a vertical erasure the quotient still contains \(G-\infty\) with at most one edge deleted, as at least one column of each type remains. Erasing an extra horizontal chord likewise does not disturb the intact paths. It remains to erase one horizontal path edge. Its position divides all row paths into left and right intervals. An interval of length at least two contains consecutive columns with distinct types; these matchings, after deleting infinity, form a spanning path on the rows. Thus all cells on that side are connected. If both sides have length at least two, the other horizontal edges crossing the break supply a bypass. If just one side is a singleton column, each matched pair on that side has two edges crossing the break, so neither is essential. Its unmatched row either has the extra vertical link or has an added horizontal chord to a nonadjacent column. A singleton column at an end of the surviving path is adjacent to the lost column; therefore that chord cannot end at the lost column and instead reaches the other side. This gives its bypass too.

## Finite certificates

Use row-major labels starting from zero, and the following edge banks. A direct certificate checks connectivity after each row or column deletion and each further surviving edge deletion (equivalently run a bridge finder after each line deletion).

- 3 by 3: the whole rook graph except edges (0,2),(1,7),(3,6),(4,5).
- 3 by 5: [[0,5],[0,1],[0,4],[0,10],[3,2],[3,4],[2,1],[3,8],[2,7],[13,10],[13,14],[4,9],[1,11],[13,8],[12,7],[12,11],[12,14],[6,5],[10,5],[14,11],[6,9],[6,7],[9,8]]
- 5 by 5: [[0,20],[0,2],[0,10],[0,5],[4,24],[3,13],[1,4],[15,10],[4,19],[3,8],[3,1],[2,22],[2,17],[1,16],[15,18],[7,6],[15,16],[6,16],[21,22],[21,23],[11,12],[17,22],[11,13],[21,6],[11,14],[20,23],[20,10],[5,7],[5,9],[24,23],[24,14],[19,9],[9,8],[19,14],[12,17],[18,8],[7,12],[13,18]]

The bridge-finder check also passed on all 120 large test shapes with m=3,5,...,25 and n=7,9,...,25. No unflagged error guarantee after the line loss is asserted. The point of the parity correction is that a missing partner must move to a nonadjacent column; pairing across just any available slot could let the same line deletion erase the backup.
