# Minimum labeled repair from the maximum-floor omission book

This crosses the marked reconfiguration idea from the [61 minimum Gilbreath fences](https://github.com/eliottcassidy2000/math/blob/54c893cb6dc7fb602e217102b68fc1753a06bb59/research/euler-gilbreath-minimum-fence-repair-filtration.md) with the [two-sided omission-host frontier](https://github.com/eliottcassidy2000/math/blob/e390b0e86a6ce415dce86dc0e5db066ae2ae1827/research/heraclitus-erdos-omission-book-floor-cap-one-cut-unbounded-surcharge.md) for Erdős #600/#1033. Count one edit when an A-vertex's omitted pair changes, even if both omitted endpoints change. The vertex labels on all shores stay fixed.

Let d≥4, r=d−2, and a=d(d−1)−1. Start from any assignment attaining the maximum B×C page floor m=(d−1)(d−2). The least number of edits needed to achieve the optimal cap m+1 while keeping the floor at least m−1 is exactly **2d−6** (for d=3 it is 1). This is an unrestricted edit result within this particular host, including unbalanced intermediate or final quotas; it does not settle either Erdős problem. The floor and cap apply to the endpoint, not every intermediate edit.

## Lower certificate

Label by 0 the original low row and column. Write x_ij for omission multiplicities and R_i,C_j for their margins; spine pages are a−R_i−C_j+x_ij. Since summing a row's pages gives (d−1)(a−R_i), the maximum floor m forces R_i≤d−1, and likewise columns. Their sum a is one below d(d−1), giving precisely one quota r and all others r+1 on each shore. Every high–high cell needs an omission, hence these cells contain exactly one each, mixed arms zero, and x_00=r. Thus the maximum-floor book was unique up to its marked low pair and A-label choices.

At the repaired endpoint put R=R_0, C=C_0, x=x_00. The floor m−1 gives R,C≤d from the same row sum. If either is d, the total available surplus over m−1 in that row or column is exactly 1; in particular its (0,0) page count cannot exceed m. The cap m+1 otherwise gives R+C−x≥2r. Together:
- If neither margin is d, R+C≤2r+2 and consequently x≤2, R+C−x≥2r.
- If a margin is d, the stronger (0,0) bound gives R+C−x≥2r+1 and x≤3.

At least R+C−x−r distinct original high–high omissions have to leave that block, just by its loss of mass. Independently at least max(0,r−x) original (0,0) omissions have to leave that cell. For d≥5, r≥3≥x, so the two cases above give at least 2r−2 edits. For d=4, the same formulas give ≥2: when x=3 the high–high loss alone is ≥3. For d=3 at least one edit is necessary and the same construction below is not needed: move any one high–high omission to (0,0); direct margins give remaining page counts in [m−1,m+1].

## Attainment for d≥4

Index the high rows and columns by 1,…,r+1. Remove high–high omissions (1,1),…,(r,r); put those r named omissions together with r−2 of the original (0,0) omissions into the mixed cells (0,i),(i,0) for i=2,…,r, one each. The (0,0) cell has two left. Row and column 1 now have quota r, all others including row and column 0 have r+1, and the high–high block is still one everywhere except the r deleted diagonal cells. The one low×low pairing has zero and cap m+1; every high×high pair has at most one omission except the old (0,0) cell, where two achieves cap m+1; the floor m−1 holds on all sites. This changes exactly 2r−2 labels. For d=10, 14 label changes are necessary and sufficient to change the maximum-floor interval [72,81] to an interval inside [71,73].

Direct replay checked all 9,045,036 cells of the displayed endpoint constructions for 4≤d≤300, including the exact changed-label count at every d. No enumeration of general graphs is claimed.