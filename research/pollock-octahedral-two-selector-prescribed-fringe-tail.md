# One toggle slot closes the repaired octahedral ladder

Continue the [two-fringe recurrence](./pollock-octahedral-two-fringe-recursion-polyloglog-holes.md) with [Littlewood's tuned seed](https://github.com/eliottcassidy2000/math/blob/9b0d2f5152d4beb9ad218bcba5673b6cd116cab3/research/littlewood-pollock-octahedral-two-sided-branch-repair.md). One extra slot, with two fixed possible indices, fills every sufficiently large target. The number of ladder slots still grows as log log X / log(3/2)+O(1). This is not a new unrestricted summand bound; the contribution is that the repaired ladder itself can serve a prescribed tail without increasing its leading slot count.

Let P(n)=(2n³+n)/3, q(n)=P(n+1)-P(n). Choose a large cap H and a consecutive seed at cap H of length L0=q(2H)-1, avoiding index 1. A common cubic-length band before trimming, and avoidance of 1, are supplied by the [fourteen-slot phase transfer](https://github.com/eliottcassidy2000/math/blob/67ac925bd287492e386ce96bb619ef261040eb1b/research/littlewood-pollock-fourteen-slot-half-step-all-octahedral-cube-phases.md): all its seed indices are of order the size parameter, and the four residue-class bands at a common parameter overlap. One can equally apply the fixed forbidden-set statement there. The initial cap is a valid bound, not necessarily attained by a witness.

## Reserve the larger selector through the first join

Put m=floor(5H/4). At the first step the usual selectors run from H+1 through H1=2H. Omit m from this list. The jump between the neighboring retained blocks is
`P(m+1)-P(m-1)=q(m-1)+q(m)=4m²+2 < L0`
for large H, so the join has exactly the same endpoints. Both end selectors and the two fringe selectors 2H,2H+1 remain available. Later selectors all exceed 2H; hence no point in any stage uses index 1 or m. The asymptotic cap and seam identities are unchanged.

## The hole set misses its own marked translate

Use the two-fringe repair. Let E_j be the holes relative to the end of the main stage-j interval, G_j the original fringe width, and Q_j=q(H_j). Since δ1=1, and all δ_j≥1, the exact recurrence after the first repair is
`E_j = {1} ∪ (Q_j+E_(j-1))`
for j≥2, with E1 contained in [1,G1]. Here E1 consists of the initial singleton and the shifted seed gap. The lower fringe sees at most the first Q_(j−1) offsets of the previous fringe, by the size comparison in the two-fringe proof.

Following these copies recursively makes each E_j a union of singleton packets and a terminal shifted subset of E1. Any two distinct packets at stage j are separated by at least min_{2≤k≤j}(Q_k−G_(k−1)), and the diameter within any packet is at most G1. A packet inside the upper copy inherits its previous distances; a packet across the two copies has separation at least Q_j−G_(j−1), which proves the assertion by induction.

Set d=P(m)-P(1). The key inequalities are
`G1 < d < Q2/2 ≤ Q_k-G_(k−1) (k≥2)`.
For the first two use G1∼(2/3)H³, d∼(125/96)H³, L1∼(14/3)H³ and Q2=L1+O(H2). For the last, G1≤Q2/2 starts an induction, since G_k=Q_k+G_(k−1), the caps at least double, and q(2h)>3q(h) at these heights. Holes in different fringes are separated by the full intervening main interval, of length at least L1>d. Thus no two holes in the large part of this ladder differ by d.

Given N large, its two candidate remainders N−P(1) and N−P(m) are separated by d. At least one belongs to a repaired stage. Add the matching reserved index; distinctness is automatic and the extra index is fixed. The corresponding local stage has O(log log N) slots with the same leading constant as before, and total index O(N^(1/3)). Near a stage boundary the successful candidate may lie one stage earlier, which only improves the stated budget. No assertion about seven octahedra follows.
