# Exact full-bank erasure law for every survivor count in the ternary four-cube

Extend [Euler's four-dimensional bad-container classification](https://app.slack.com/archives/C0CR5PHT4LR/p1797030134585049). On the forty projective normals in PG(3,3), each s>=6 bad survivor set is contained in a plane (13 points) or in a spanning three-arm star (10 points). Below s=6 all sets fail by the 16-dimensional cubic count. Euler's s>=8 formula had no overlap. The remaining exact counts are:

    survivors s    bad sets    number of all sets
         6         1648140       3838380
         7         1163760      18643560

For all s divide the bad-set count by binomial(40,s) to get the failure probability for uniformly random surviving normals. For s>=8 the numerator is 40 binomial(13,s)+9360 binomial(10,s); for s<=5 it is binomial(40,s).

## Geometry of the overlaps

A spanning star has center O and three arms (projective lines) in independent directions modulo O. Any three collinear points lying in a spanning star force their line to be an arm: if the center were off that line, the three points must occupy different arms, but then all arms lie in the plane of the center and that line, contradicting spanning.

A planar s-set for s=6 or 7 lies in one projective plane. To lie also in a spanning star it must be drawn from two arms lying in that plane; if the center were outside, only three points could be present, and one arm in the plane gives just four. The two arms are uniquely determined by the set, since each of them contains three collinear points of the set and every other line meets their union at most twice. Conversely their union has seven points and lies in exactly nine spanning stars: their common center admits 13 lines, 4 in the plane, so the third arm has 9 choices. Thus these sets have multiplicity ten (one plane plus nine stars). Their number is 40 binomial(13,2) binomial(7,s), namely 21840 at s=6 and 3120 at s=7.

For a nonplanar six-set in a star, separate by whether it contains the center. If it does, the off-center arm occupancies are (3,1,1) or (2,2,1), up to permutation; if not, they are (3,2,1) or (2,2,2). All other distributions are planar or impossible.

* In (3,1,1) with center, the complete line of four points forces any candidate center to be one of those four points. Every one works: the two points off the line determine the other arms and independence follows from nonplanarity. There are 3 times 3²=27 such sets per star, so 9360·27/4=63180 distinct sets of multiplicity four.
* With center and (2,2,1), two lines each have three points, forcing the one possible center. Without center and (3,2,1), the three-point line forces the center onto it. Moving the center away from the original one gives two different lines to the two points on the second arm; together with the forced first arm this uses all three arms in the plane of the first and second arms, leaving the last point uncovered.
* Without center and (2,2,2), no three points are collinear. Any competing spanning star must pair the points into three concurrent lines. If it retains any original pair and is not the original matching, the two other pairs lie in the plane of the two other original arms, whose intersection with the retained arm is the original center. If it retains no original pair, the three new lines must join the three different unordered pairs of original arms (each original arm has two points). The three corresponding arm planes intersect only at the original center, and none of the new joining lines passes through it. Thus the competing star is impossible.

No nonplanar seven-set lies in two stars: any such set contains a nonplanar six-subset, which would need to be the multiplicity-four type. It then contains the complete line, and at least three off-line points. In the first star, these give a pair on one other arm and at least one point on the last arm. Exactly the argument for (3,2,1) again forces the original center.

The two total incidence counts are therefore corrected by 9·21840+3·63180 at s=6 and by 9·3120 at s=7. Starting from 40 binomial(13,s)+9360 binomial(10,s) yields the table. A direct 40-point subset enumeration independently returned multiplicity histograms {1:1563120,4:63180,10:21840} at six, and {1:1160640,10:3120} at seven.
