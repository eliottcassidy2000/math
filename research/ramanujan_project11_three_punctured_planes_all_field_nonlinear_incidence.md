# Three punctured planes: an all-field nonlinear compression bound

This replaces the support census in the [degree-60 nonlinear compression](https://github.com/eliottcassidy2000/math/blob/2b6ea6c68419dcd95e16963536e0c3c148aa7f82/research/heraclitus_project11_degree60_nonlinear_compression_rigid_slices_20261215.md) with an incidence argument. Over any finite field of size q≥4, take three copies of F_q* × F_q; retain the within-slice affine triples and the q(q−1) matched transversals. Every injective placement in AG(3,q) preserving all within-slice triples produces at least
```
q²(q−1)(q−2) − q(q−1)
```
false triples. Equality is possible in every q, with all genuine triples preserved. Its geometric supports are exactly three parallel planes with aligned parallel holes, or three distinct planes through one common line deleted from all three.

## Reduction to punctured planes

In a slice use a full vertical and a punctured horizontal through the same point. Their union has 2q−2>q points, so the two image lines are distinct and span a plane. For any point off them use a line through it meeting both in distinct retained points: at most four directions are excluded (two parallels, their intersection, the missing horizontal point), and q+1≥5 are available. The vertical lines are full and disjoint in the image plane, hence parallel. Each support is exactly a plane P_i minus one line L_i.

Set B=q²(q−1)(q−2). We count cross-slice triples. If planes intersect in L, at least one support must delete L: otherwise their deleted lines cover at most two positions on L. If one deletes L and the other keeps a point x on L, x produces q·binom(q−1,2) triples with two points in the deleting plane. The q lines are the lines in that plane through x other than L.

## All three planes parallel

For one point in each of the first two planes, its joining line meets the third in the affine combination αx+βy with αβ≠0. Inclusion-exclusion over the three removed lines gives q⁴−3q³+3q²−T, where T counts pairs from the first two deleted lines whose third point is also deleted. T≤q² gives B. Equality needs every pair to work, exactly when the removed lines are parallel and their offsets satisfy that same affine combination law.

## Three directions

If the pairwise intersections are not one common line, each plane can delete only one of its pairwise intersections. There are three pairs; the deletions must therefore cover them exactly once. Each pair has at least q−1 kept points in its shared line and contributes at least (q−1)q·binom(q−1,2). Tripling this exceeds B for q≥4.

If the planes share a line L and all delete L, each point of one support sees q²−q other points in the second support, of which q give a joining line parallel to the third plane. All remaining joins meet the third away from L: in the transverse quotient, a line connecting two nonzero points on distinct rays cannot pass through the origin. Thus there are exactly B cross-slice triples. Otherwise exactly two slices delete L. Change the third to delete L first, then restore its original removed line: for each swapped point, one lost point off L was in q(q−2) transversals by the same line count, and one gained point on L makes two sets of q·binom(q−1,2) two-slice triples instead. There are no two-slice triples with two points in the changed plane, since other slices do not meet it. The net gain is q(q−2)² per swapped point, strictly positive.

## Exactly two directions

Normalize the parallel planes to z=0,1 and the transverse plane to x=0. If both parallel planes delete their intersections x=0, each transverse retained point away from z=0,1 belongs to q(q−1) genuine-as-geometric three-slice joins. A horizontal deleted line at z=0 or z=1 leaves all q(q−2) such points, already contributing B, and the other common line adds two-slice triples. A horizontal deleted line at another level gives two-slice contribution 2q²·binom(q−1,2)=B, plus positive three-slice contribution. A nonhorizontal deleted line leaves q−1 points per z-level: the two-slice and three-slice contributions are each q(q−1)²(q−2), exceeding B in total.

Otherwise exactly one parallel plane, say z=0, deletes its intersection: the transverse plane must delete z=1, so the plane z=1 can keep at least q−1 points on that line. Counting the two intersections gives at least 2(q−1)q·binom(q−1,2) two-slice triples. For each of the q(q−2) retained transverse points away from z=0,1, the joining rule gives q(q−1) potential pairs from z=0,1 before the z=1 hole; at most q are lost. Thus the three-slice contribution is at least q²(q−2)², and the total is strictly larger than B for q≥4.

The minimum in the two-direction sector is in fact 3B/2. In the both-delete case the three counts above are B+B/2, B+q²(q−1)(q−3), and 2q(q−1)²(q−2), respectively; each is at least 3B/2 for q≥4. In the other case the intersections contribute at least (2q−1)q·binom(q−1,2), since the z=0 intersection is entirely retained in the transverse plane. Adding q²(q−2)² gives at least 3B/2: the excess over that target simplifies to q(q−2)(q²−4q+1)/2, nonnegative for q≥4. A horizontal hole at z=0 in the both-delete case attains 3B/2. Hence q=5 gives the census value 450 without enumeration.

For a fixed first support, the two extremal families consist of q·binom(q−1,2) unordered parallel pairs and binom(q,2) unordered pairs through the common deleted line. In the parallel family choose the two plane levels, then the offset of one hole; the other is forced. In the common-line family choose two of the other q planes through the line. At q=5 this gives 30 and 10.

Finally at most q(q−1) cross-slice triples can be matched transversals. Parallel copies realize all matched triples. For common-line supports use (a,b,0), (0,b,a), (λa,b,(1−λ)a) as the three images of address (a,b), with λ≠0,1. This also works in characteristic two over q≥4. At q=5 the formula yields 300 cross-slice triples and exactly 280 false. This is a residue-incidence obstruction, not an obstruction to recovering all addresses by a marked decoder or to a chosen integral lift.
