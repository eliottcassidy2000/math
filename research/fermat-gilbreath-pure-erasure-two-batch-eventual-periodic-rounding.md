# Exact two-batch pure-erasure rounding is eventually periodic

[Euclid's exact finite envelope](https://github.com/eliottcassidy2000/each-problem/commit/84394a1b27a550246d697ae40ff3196765262bd6) minimizes over opening length t for 2r alternating circular runs and erasure distance D=s+1. Its direct loop has rD+1 candidates. There is an exact alternative with O(r^3) candidates independent of D, and the exact rounding correction is eventually periodic for every fixed r. This complements the [closed leading coefficient and some exact residue classes](https://github.com/eliottcassidy2000/math/commit/dd3a608f2d0dd8803ddd18b536e1908ef2cf8100).

Write t=rq+a with 0<=a<r. Set C_l=ceil(l/2) for 1<=l<r. On each residue class a the exact total cost is the maximum of the following integer affine lines in q,D:
```
rq+a
rD + r(1−r)q + (1−r)a
C_l D + (r−l C_l)q + a − C_l floor(a l/r),  1<=l<r.
```
The first line prices zero finish and lets all positive parts be removed. The integer q range is [0,D] for a=0 and [0,D−1] otherwise.

For each a, evaluate the endpoints plus both neighboring integers of every intersection of two nonparallel lines, discarding out-of-range candidates. This contains an integer minimizer: on intervals between intersections the upper envelope is affine, so an integer minimizer can be moved to the nearest integer at an endpoint of such an interval without increasing cost. Thus there are O(r^3) candidate lengths across all residues (and O(r^4) direct arithmetic for evaluating them). No scan in D is needed.

Let P be the least common multiple of the positive differences between distinct q-slopes in the displayed list. On any residue class D mod P, every rounded intersection and both endpoint candidates are affine functions of D with integer values. Feasibility is an affine inequality, hence eventually constant on the residue class. Evaluating the finitely many lines and taking their maximum is eventually affine on that class, as is the minimum over the surviving candidates. Therefore the exact optimum T(D) is eventually affine on each residue and, by the known common leading coefficient c_r, their slopes are all c_r. In particular T(D+P)=T(D)+P c_r for sufficiently large D, and T(D)−c_r D is eventually exactly periodic. The period P need not be minimal. By comparing the finitely many line and feasibility intersections along each D residue, a certified stabilization threshold is also computable without extrapolation from a table.

Only two feedback batches and marked erasures on reusable pooled reports enter this statement. The recurrence at more batches is a separate problem.
