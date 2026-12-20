# The first two recurring phase gaps for nested metric grids

[Cauchy's dyadic phase theorem](https://github.com/eliottcassidy2000/math/blob/bf1328d50ceea865d73b1cb597b4541d2d4830e7/research/cauchy-erdos935-diamond-nested-phase-gap.md) finds the first positive recurring disagreement 2/3. The next possible value is already separated: **4/5**. More generally, at any integer branching base B≥2 the first two positive values are exactly

    2/(B+1)     and     2B/(B²+1).

This concerns the geometry of metric-grid registers in the limiting diamond model, not finite optimal entropy at the next order and not actual prime blocks.

## Reduce optimal relabeling to an expanding circle map

Use N=B^j metric cells and the shifted endpoint convention of the cited result: interior cuts (i+theta)/N, i=0,…,N−2 and 0,1 at the ends. Coarse cuts persist when the next phase is B theta modulo one (represent 0 by 1). Comparing two such banks at depth j thus advances the relative phase by multiplication by B on the circle. At any one depth the optimal aggregate labelwise L1 discrepancy is

    2 ||relative phase|| + O(1/N),

where ||·|| is distance to the nearest integer. Indeed each ordinary interval can match at most (1−||phase||)/N of an ordinary interval on the other grid. Identity or a one-slot shift attains that overlap for all except a bounded number of end cells. Both signs of the phase shift are allowed in the comparison, and the large-depth limit is unchanged by fixing the default label. Thus the recurring-gap question is exactly the limsup of absolute signed centered phases.

## Two isolated small dynamics

Write x_j for the centered representative and set R1=1/(B+1), R2=B/(B²+1). Suppose a nonzero orbit is eventually bounded by some R<R2. Because B R<1, while the sign stays the same the absolute value grows by B. A sign flip must therefore occur. At the first sign flip, the new magnitude is at least 1−B R. If the next step kept that sign, its magnitude would be at least B(1−B R)>R, impossible by the definition of R2. The same argument after each subsequent flip forces perpetual alternation. On this branch the new magnitude is 1−B times the old magnitude (that is, 1−B|x_j|), and displacement from R1 expands in absolute value by B. Boundedness forces exact equality with R1 once that branch has been reached. This proves that every orbit with limsup smaller than R2 either lands on zero or eventually enters the alternating two-cycle. In particular the first positive recurring discrepancy is 2R1 and is attained only by eventual entry to that cycle.

The period-four signed cycle

    R2 → −1/(B²+1) → −R2 → 1/(B²+1) → R2

really occurs by multiplication by B modulo one. It attains 2R2, proving the gap between the first two possible positive values. In the binary case its representatives are 2/5,4/5,3/5,1/5 and the one-depth discrepancies alternate between 4/5 and 2/5. For base three, the first two positive recurring discrepancies are 1/2 and 3/5. No assertion about all phases attaining the second value is needed.