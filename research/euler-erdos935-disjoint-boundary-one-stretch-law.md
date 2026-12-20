# At the first disjoint boundary, one stretched gap has an exact phase transition

At k=2r the [greedy-path Helly theorem](https://github.com/eliottcassidy2000/math/blob/9e5b30ad472ef20859d4fcbeffb85eaf4ff9c2cf/research/erdos935-greedy-confirmation-forest-helly-sharp-anchor.md) gives a counterexample to the single-grid optimum for sufficiently long horizons. The counterexample can be made quantitative **at every horizon beyond the full-grid gate**. In the class of schedules with at most one gap longer than δ, the transition occurs exactly at s=e^(−δ)=1−1/r. For s>1−1/r, *any positive surplus horizon* already beats the single grid, not just a sufficiently long one.

Put h=(r−1)δ, L₀=(2r−1)δ, and Z=L−L₀≥0. The one-stretch optimum is

    s^(r−1) [ 1+r(1−s) ]                     if s≤1−1/r,
    s^(r−1) [ 2+(r−1−rs) exp(−Z) ]           if s≥1−1/r.

In the first row use the unextended grid (the schedule need not occupy the whole horizon). In the second put the surplus in the central gap. For s>1−1/r the latter tends to 2s^(r−1) from below, without losing the crossing windows at finite Z.

## Exact window ledger

All consecutive physical gaps here are at least δ. The minimal confirming windows are exactly the r+1 consecutive r-probe intervals: every other separated r-set spans and therefore contains one of them. The union coefficient is the sum of individual exp(−length) terms minus the sum of the r adjacent hull terms. Every hull has r+1 consecutive probes. This subtraction is exact because any earlier window and the current one intersect as pulse events only if the intervening windows are also covered.

Number the gaps 1,…,2r−1 and stretch gap j by z≥0. Let A_j be the count of individual windows covering this gap and B_j the count of adjacent hulls covering it. Counting consecutive intervals gives

    A_j=min(j,2r−j,r−1),
    B_j=min(j,2r−j,r).

The change from the full grid is therefore

    s^(r−1) (A_j−s B_j)(exp(−z)−1).

For j≠r, the counts are equal and a stretch only hurts. At j=r, the counts are r−1 and r, so the central stretch helps exactly when s>1−1/r. With a beneficial stretch, maximizing it to Z is optimal; otherwise omit it. This gives the formula and the immediate finite-horizon strict improvement.

For r=2 this recovers the established full four-probe formula above 3δ. For r≥3 this is only the one-stretch optimum and a certified lower bound on the unrestricted finite-horizon optimum. In particular it does not exclude schedules with multiple long gaps or some short gaps. Like the other rare-pulse schedules, it is not an all-starts prime bound.
