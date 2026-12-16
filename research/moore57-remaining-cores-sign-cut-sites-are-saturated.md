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

* In the asymmetric 30 profile, a cut site's negative bank consists of four noncut interior sites and exactly one one-axis wing. All five eligible lines in the six-heavy family and all four eligible lines in the five-heavy family are used.
* In the symmetric 31 profile, the bank consists either of four noncut interior sites and one corner, or of three noncut interior sites and two distinct one-axis wings. In the latter case the wings need not be on opposite axes. There are exactly two dirty incidences in the bank.

For two cut sites on different rows and columns, the saturated ball now forces exactly one shared negative neighbor, since the cut sites themselves are independent. Cut sites on the same row or column cannot have a shared negative neighbor. This is a marked pair decomposition of the cut support, stronger than merely bounding the number of cut edges.

## At most nine crossings in either profile

Write c for the number of cut sites. Each has five negative neighbors, none of them cut. For each of the n−c noncut negatives let j be its degree into the cut. Then sum j=5c. The saturated pair decomposition proved above gives
`Σ binom(j,2)=binom(c,2)−P`,
where P counts the unordered same-line pairs of cut sites. All cut sites are interior and hence have both coordinates in the heavy families; occupancy in the M heavy lines gives `P≥2c−M`. Also `binom(j,2)≥2j−3` holds for every nonnegative integer j, so
`binom(c,2) ≥ 15c−3n−M.`
For n=30, M=11, the previous cut bound was c≤15. On 10≤c≤15 the convex quadratic binom(c,2)−15c+101 is negative at both endpoints and hence everywhere. For n=31, M=10, the previous bound was c≤19, and the same argument applies to binom(c,2)−15c+103 on 10≤c≤19. Thus both profiles have **c≤9**, without enumerating a single layout.

At c=9 the equality ledger is already short. The total excess of binom(j,2) above 2j−3 is at most two for n=30, at most four for n=31, using the same P bound. In particular all but at most two (respectively four) noncut negatives have either two or three cut neighbors. The excess at a site is (j−2)(j−3)/2; this gives a named per-site error budget for any search of the nine-cut branch.
