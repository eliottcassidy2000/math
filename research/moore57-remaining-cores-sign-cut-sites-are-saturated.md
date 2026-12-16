# Every surviving sign-crossing site is a saturated interior center

Transfer the [zero-crossing proof in the symmetric 30-core](https://github.com/eliottcassidy2000/math/blob/82cd5f47bd84fb25e2a8a1b754d9a416caebbaa9/research/ramanujan_moore57_core30_no_sign_crossings.md) to the [other two profiles](https://github.com/eliottcassidy2000/math/blob/fb0d3000758a3121dbbab83972a6d2fdaaf9eb07/research/moore57-397-core30-31-positive-negative-cut-budget.md). Conditional on a 397-coclique in a marked Moore-57 edge grid. This gives named restrictions on the cut without excluding these core sizes.

Let N be the negative core of size n, t(v) the number of nonheavy coordinates at v, and k(v) its number of positive neighbors. The symmetric size-31 profile has 10 heavy lines altogether, while the asymmetric size-30 profile has 11. In the latter every negative site lies on a heavy line of the exceptional axis and none meets the exceptional head, by the cited profile classification. Thus the head defect on every negative equals t and d(v)=4+t(v)+k(v) is the degree inside N in both cases. Write M for the total count of heavy lines, 10 or 11.

The negative neighbors of v use each line at most once and cannot use v's two lines. Consequently their total dirty-coordinate count is at least
`2d(v)−(M−2+t(v))=10−M+t(v)+2k(v)`.
Their radius-two destinations inside N are all distinct and avoid all same-line sites. The heavy lines through v forbid at least 4(2−t(v)) other sites, hence
`sum_{u~v in N} d(u) ≤ n−9+4t(v)`.
Keeping the previous coordinate lower bound, the left side is at least 26−M+5t(v)+6k(v). Therefore
`t(v)+6k(v) ≤ n+M−35 = 6`
in both profiles.

In particular every cut site is interior and has exactly one positive neighbor. Moreover it forces **equality** throughout the two-step calculation: both its lines have exactly five negatives; it is nonadjacent to all other cut sites; its five negative neighbors collectively use every heavy line other than its own lines, and it reaches every eligible negative site within two steps.

* In the asymmetric 30 profile, a cut site's negative bank consists of four noncut interior sites and exactly one one-axis wing. All five eligible heavy lines perpendicular to the exceptional axis are used, and all four eligible heavy lines in the other family are used.
* In the symmetric 31 profile, the bank consists either of four noncut interior sites and one corner, or of three noncut interior sites and two distinct one-axis wings. In the latter case the wings need not be on opposite axes. There are exactly two dirty incidences in the bank.

For two cut sites on different rows and columns, the saturated ball now forces exactly one shared negative neighbor, since the cut sites themselves are independent. Cut sites on the same row or column cannot have a shared negative neighbor. This is a marked pair decomposition of the cut support, stronger than merely bounding the number of cut edges.
