# A modular lower bound on the loss below a maximal-arc cap

For a projective plane of order q, suppose point marks are nonnegative integers and each line has total at most j, 2≤j≤q. The [zero-baseline pencil cap](https://github.com/eliottcassidy2000/math/blob/8275444b95ed768a59553282343b506d529ff43c/research/singleton-projective-plane-mask-defect-maximal-arcs.md) is N=(q+1)j−q. It is exact at zero baseline if and only if a maximal j-arc exists. Here the gap below N can be **linear in q**, rather than just nonzero. This differs sharply from [the positive-baseline bound](https://github.com/eliottcassidy2000/abstract-structures/blob/d9a372201fd8347f4ca21e404e124e1d0900add6/abstract-concepts/projective-plane-coalition-exact-eventual-residue-table.md), which is attained after one uniform layer in PG(2,q).

## External-pencil slack inequality

Suppose a feasible weighting has W=N−δ marks with 0≤δ<j. The pencil through any point gives W+q u_P≤(q+1)j, hence u_P≤1+δ/q<2. Thus it is an ordinary set. Put X=q²+q+1−W for the number of external points. On every nonempty line L define e_L=j−|L∩S|. At each marked point the sum of its pencil's e_L is exactly δ, so 0≤e_L≤δ on the nonempty lines.

An external pencil partitions the set S. Excluding its empty lines, its summed e_L is congruent to −W≡q+δ mod j. Let r be the least nonnegative residue of q+δ mod j. The summed external slack is at least rX. On the other hand the sum through marked points is δW, so
```
sum_nonempty L e_L (j−e_L) = δW.
```
Each term e_L is counted at q+1−j+e_L external points. Consequently
```
r X (j−δ) ≤ δ W (q+1−j+δ).
```
This is a necessary condition, not a construction. At δ=0 it gives the usual divisibility restriction. At positive δ it can rule out an entire interval of near-maximal totals.

For example let q be any multiple of eight and j=3q/4. For 0≤δ≤q/8 we have r=q/4+δ and X≥q(q−j), W≤qj. The necessary inequality would therefore imply
```
(j−δ)(q−j) ≤ δj(1+1/(q−j+δ)).
```
The left side is at least 5q²/32 and the right side is at most (3q²/32)(1+4/q), strictly smaller for q≥8. The integer optimum is therefore at most N−q/8−1. In particular this holds throughout the Desarguesian dyadic family q≥8, j=3q/4, even though adding one uniform layer restores exact attainment. For q=16, j=12 the unsimplified inequality rules out δ=0,1,2,3, so at most 184 marks can fit against cap 188.

## The one-missing-point case

For δ=1 the nonempty line sizes are j−1 and j. Every marked point lies on exactly one deficient (j−1)-line, so there are q+1 deficient lines. At an external point, the number of deficient lines is congruent to q+1 mod j. The mean of this number over external points is 1+q/X<2, because the incidence count is (q+1)(q+2−j)=X+q and X≥q+2. Hence that residue is either zero or one.

- If j divides q, every external point lies on at least one deficient line, and every marked point lies on one too. The q+1 deficient lines cover the plane and therefore form a pencil, by dualizing the elementary fact that a blocking set of size q+1 is a line. Indeed, a partial secant of a noncollinear blocking set with at least two selected points leaves an unselected point on that secant; the other q lines through that point require q further selected points. Adding the pencil center uniquely completes the maximal arc.
- If j divides q+1, an external point on a deficient line is on at least j deficient lines. Count the other q deficient lines at their intersections with one such line. Its q+2−j external points force q≥(q+2−j)(j−1), equivalent to (j−2)(q+1−j)≤0. Thus j=2. This is the ordinary odd-order oval exception, not an extendible hyperoval.

This gives an elementary proof of unique extension in the divisible case, consistent with the classical almost-maximal arc result [recorded by Maes](https://backoffice.biblio.ugent.be/download/4337015/8632602#page=21). Exact enumeration in orders 2, 3, 4 gives counts of one-below-cap sets for j≥2 respectively (28), (234,117), and (1008,0,336). All extend uniquely except the 234 ovals in order 3. The larger lower bounds above concern the exact worst shortfall of the line-mask verifier at zero baseline, not an unmarked tournament or an arithmetic trajectory.
