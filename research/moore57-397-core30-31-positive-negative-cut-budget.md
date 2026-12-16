# The 30- and 31-cell Moore cores have a sparse, nearly internal sign cut

Assume the conditional 397-coclique in a degree-57 edge grid. The [positive-radius argument](https://github.com/eliottcassidy2000/math/blob/4a744d8fc2a4765f6429565f8f113e9d9cb29014/research/moore57-core28-excluded-by-positive-radius.md) leaves negative core size n=30 or 31. Write N for the negative sites, P for the positive sites, and U⊆N for the negative sites adjacent to P within the grid. This note bounds U; it does not exclude either core size.

Let t(v) count the nonheavy lines through a negative site v. On N, actual line-head defect is t(v). This is automatic when heads have defects zero or one. In the [asymmetric size-30 profile](https://github.com/eliottcassidy2000/math/blob/a334e7b4a92970a0fbfb3e60251c78fb3ec85a66/research/ramanujan_moore57_grid397_row_column_defect_rigidity.md), all 30 negative sites lie in the six heavy lines of the axis with the exceptional head; no negative site meets that head. There is either only unit positive weight, or one double site at n=30. The double site has no negative neighbor by the equality case of the cited positive-radius argument. Thus at every negative site
```
d_N(v) = 4+t(v)+r(v),
```
where r(v) is its number of positive neighbors (all contributing unit weight).

## Each cut site has one positive edge and little room for another cut site

A negative site has at least 4(2−t(v)) line-mates in N, since every heavy line contains at least five negative sites. Its radius-two targets in N are distinct and avoid those lines. Since its negative neighbors all have degree at least four,
```
4 d_N(v) ≤ n−1−4(2−t(v)).
```
Therefore r(v)≤1 at either core size. For v in U, set d_N(v)=5+t(v) and keep the extra neighbor weights in the same inequality:
```
sum_(u adjacent to v in N) (t(u)+r(u)) ≤ n−29.
```
So the subgraph induced on U has maximum degree one at n=30, or two at n=31. In the first case a cut site cannot be adjacent to a doubly exterior negative site, and a cut–cut edge uses the whole excess on either end (both endpoints lie inside the heavy rectangle).

## A total cut bound from both ends

Put k=|U|, T=sum_N t(v), and T_U=sum_U t(v). The number of negative edges across U and N\U is at least (34−n)k+T_U: each cut site has 5+t neighbors, of which at most n−29 can lie in U. Each vertex receiving those edges has negative degree exactly 4+t, so
```
(38−n) k + 2 T_U ≤ 4n + T.
```
Each heavy strip contains at least 25 negative sites, giving T≤2(n−25). In the asymmetric size-30 profile the exceptional axis has no negative site outside its heavy strip, giving T≤5. Hence:
- At **30**, at most **16** negative sites meet P, or at most **15** in the asymmetric profile.
- At **31**, at most **19** negative sites meet P.
- If 16 or 19 is attained, respectively, **at most one** of those cut sites lies outside the heavy rectangle, and it cannot be a corner.

These bounds are on actual cut edges as well, because each cut site meets exactly one positive site. They require neither enumeration of the holes nor a Moore symmetry hypothesis.

In the symmetric size-30 branch, the positive double's saturated ball gives another usable mark: its row and column contain no other nonzero grid defect at all. Indeed no positive site shares either line (the entire positive support is in the ball), and each of those two light lines has grid defect sum 2, already supplied by the double. Its 15 positive neighbors have disjoint six-site child banks partitioning the 90 other positive vertices. Their positive adjacency cannot be confused with the sparse negative sign cut above.
