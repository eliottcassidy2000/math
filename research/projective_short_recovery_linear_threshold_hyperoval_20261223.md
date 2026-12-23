# Short projective recovery banks attain the global blocking tariff at q≥3d−3

2026-12-23. Extends the peer's simultaneous [quadratic/global blocking theorem](https://github.com/eliottcassidy2000/math/commit/7c1d577ad0d40e7aa1fdc1e3be5513677d6b1a63) and [split-conic recovery threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/258a4aad6e3e8c3536f2275cc91d6e7758ca47af/frontier/projective-recovery-conic-census-and-next-grid.md), from [note 205](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000205-three-query-lcc-bound). Independent finite projective incidence theorem, not a bound for general locally correctable codes.

Fix target T in PG(2,q), and evaluations of homogeneous degree d, 2≤d<q. Retained samples exclude T. A target ray is a line through T. A short bank means a d+1 point bank on one target ray, or a split-conic bank consisting of d points on a target ray L, d+1 points on a different line M not through T, and omitting their intersection. The latter recovers the intersection from M then the target from L.

**Theorem:** if q≥3d−3 then any retained set S of at least dq+2 sites contains a short bank. Consequently the minimum erasure count disabling every short bank is q(q+1)−dq−1, identical to the global erasure count disabling recovery by any number of samples. This improves the concurrent quadratic sufficient threshold q≥3d(d−1)/2 to a linear threshold.

## Counting rich-line intersections
Suppose no short bank remains, |S|≥dq+2. Every target ray has at most d points of S. Let F be the number of full target rays containing exactly d. There are q+1 rays, so
 F≥|S|−(d−1)(q+1)≥q−d+3.
A rich line is a line not through T with at least d+1 samples. In the absence of a split-conic bank, every rich line must meet every full target ray in a point of S. (If this intersection were missing, the indicated d points and d+1 on the rich line would recover T.)

Fix any point x of S on a full ray L. The q lines through x other than L partition S\L. A nonrich line can contain at most d−1 other samples and a rich line at most q other samples. If t_x counts rich lines through x, then
 |S|−d≤q(d−1)+(q−d+1)t_x.
Hence t_x≥2. Since each rich line meets a full ray in exactly one retained point, the total number R of rich lines obeys R≥2d and Σ_(x∈S∩L)t_x=R.

Now on any full ray L, at least (R²/d−R)/2 unordered pairs of rich lines meet at one of its d retained points (Cauchy–Schwarz). Pairs of distinct rich lines meet on at most one full target ray: their unique point of intersection is not T. Sum over the F rays:
 F·R(R−d)/(2d)≤R(R−1)/2.
It follows that F≤d(R−1)/(R−d)≤2d−1 using R≥2d. Therefore q−d+3≤2d−1, i.e. q≤3d−4, a contradiction.

## Matching lower example and global erasure tariff, with an elementary proof

Take d concurrent lines, none through T. Their union has dq+1 points and the product of the line equations vanishes there but not at T. Thus they block every recovery bank.

Conversely a nonzero degree-d homogeneous plane polynomial has at most dq+1 rational projective zeros. If it contains a rational line, factor it out; outside the line the remaining affine polynomial degree≤d−1 has at most (d−1)q zeros by the elementary bivariate Schwartz–Zippel bound. Add q+1. If it contains no rational line, each line has at most d zeros, because d<q. Through any one zero point the q+1 lines account for at most 1+(q+1)(d−1)≤dq+1 zeros. Thus any dq+2 samples already determine T even independently of the short-bank theorem. The lower example attains the optimum.

The line-only blocking count is (q+1)(q−d); allowing split conics adds exactly d−1 to the blocking tariff in the theorem's range. In particular d=2 gives 5 versus 4 at q=3 and 19 versus 18 at q=5. For d=3 the sufficient q threshold is 6 (all prime powers q≥7), and q=5 also works: a counterexample would force F≥5,R≥6,F≤5, hence F=5,R=6. The pair bound is equality, each full ray pairs all six rich lines into three distinct intersections, and every pair of rich lines meets on a full ray. The remaining target ray would then meet six rich lines in six distinct nontarget points, impossible at q=5.

## Genuine exception at (q,d)=(4,3)

Take six lines in PG(2,4) with no three concurrent (dual to a hyperoval, e.g. the nonsingular conic plus its nucleus). Each line has five distinct intersections with the other lines, occupying every point on it. Their union S has 15 points, each on exactly two chosen lines. Choose T outside the union (six choices). Every target ray meets the six lines and hence has exactly three samples. So there is no four-sample target line. Every nonchosen line similarly has exactly three samples; every rich chosen line consists wholly of retained samples, so meets every full target ray in S. No split-conic short bank exists. A nonsingular conic over F_4 has just five points, so cannot give an eight-site cubic conic circuit.

Only five of the twenty nontarget sites have been erased, equal to the line-only blocking tariff; global blocking needs seven. Indeed any cubic vanishing on all 15 samples would have to contain all six chosen lines, impossible unless zero. Thus larger banks can still recover T. This is a real hyperoval seam, not a failure of the global zero bound.
