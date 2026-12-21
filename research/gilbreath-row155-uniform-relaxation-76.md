# The row-155 distance-40 design has an integral orbit-count relaxation

Use [the twenty balanced cut orbits](https://github.com/eliottcassidy2000/math/blob/8d5533c1e766c16aa4c079b907314ca8111f49f9/research/gilbreath-row155-all-lies-uniform-cut-period.md), in its (A,B,X,Y,L,R,F) convention. The following **integer numbers of cuts per orbit** give exact uniform distance 40 and total length 76 when spread uniformly *fractionally* over the masks in each orbit:
```
0101215 216 0
0011116 9 0
0011134 90 2
0211114 135 2
2011114 810 8
0101233 240 0
2101213 2160 26
0101035 24 4
2101015 432 8
2101033 240 2
0211132 90 2
0011332 15 2
2011132 540 4
2000224 810 12
0200224 135 4
0211330 1 0
2000026 36 0
2011330 6 0
0200026 6 0
0000226 9 0
```
The second field is orbit size, the third its total cut mass. This solves the relaxed orbit-count problem at the smallest allowed distance and shows that any further obstruction at 40 lies in choosing individual masks, not merely their orbit totals or the rational lower bound. It is not a 76-physical-read certificate.

Exact verification: enumerate the 6,004 balanced masks as in the linked note. Let a_{ij,O} count masks in orbit O separating pair ij; for each of the 190 pairs verify Σ_O a_{ij,O}·x_O/|O|=40. This can use the common denominator lcm of the twenty orbit sizes; the displayed table has been checked on all pairs. At distance40 the remaining concrete design problem is a 0/1 or nonnegative integer system on individual masks, with each pair sum 40. This is a stricter demand than the indicated rational allocation and need not be restricted to these particular orbit totals.
