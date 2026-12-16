# Exact distinct-query budgets for staggered-depth Gilbreath guards

In the [half-unit staggered-depth model](https://github.com/eliottcassidy2000/math/blob/2ece28bc213292156aae0238d55f09177ac0190c/research/gilbreath-one-guard-staggered-depth-cuts.md), two depths have known guard values, and a report is a signed difference of guard values at two depths. Reports must use distinct **physical pairs** before contracting the two known depths. Write d=2e+s+1 for the required distance (e wrong reports, s erasures). The cited cut criterion is exact even on synthetic anchored parity tapes. No claim here bounds actual consecutive-prime guard heights.

## Recovering all depths

With k≥1 unknown depths and a≥1 known depths (a=2 in the half-unit model), the exact cost is
```
k                         for d=1;
ceil((k+1)d/2)            for 2≤d≤k;
kd−k(k−1)/2               for k<d≤k+a−1;
impossible                for d>k+a−1.
```
For d=1 each component of unknown depths must reach at least one known depth, and a tree to one known depth attains k. For d≥2 every unknown singleton needs degree at least d, and the cut containing all unknowns needs at least d links to known depths. Thus twice the total report count is at least kd+d. At most k(k−1)/2 distinct edges can be counted twice in the degrees of the unknowns, giving the second lower bound kd−k(k−1)/2. A singleton has at most k+a−1 possible neighbors.

For 2≤d≤k use the classical [Harary graph](https://pmc.ncbi.nlm.nih.gov/articles/PMC220921/) on the k unknown depths plus one known depth: it is d-vertex-connected, hence d-edge-connected, and has ceil((k+1)d/2) edges. Every pair is an allowed report, so no chronological edge restriction applies. For k<d≤k+a−1 form the unknown clique and link all its vertices to the same d−k+1 known depths. A nonempty cut shore of u unknowns and no knowns cuts u(d+1−u) edges, at least d for 1≤u≤k≤d. This attains the second lower bound. This is unlike the [charged Pascal query bank](https://github.com/eliottcassidy2000/math/blob/46f3ba2855321a040c77b9bb361053bab8feb6f5/research/gilbreath-overlap-error-correcting-coefficient-cuts.md), where the entire charged set is neutral and no anchor-degree term is necessary.

## Recovering one wall height: two unknown adjacent depths

Keep the original two known depths, and let k≥2 include the two marked unknown depths. Protecting just those two has exact cost 2 at d=1, 2d−1 at d=2,3, and 3d−5 for 4≤d≤k+1. Larger d is impossible by a marked singleton cut.

Both marked degrees must reach d and only their mutual edge can be counted twice, so at least 2d−1 reports touch a mark. The cut with all unknown depths on one side also needs d reports crossing to the knowns. At most four such reports can touch a mark, hence at least d−4 *additional* reports if d≥4. For d=1 take a two-edge tree. For d=2 or 3 join the marks by an edge and put d−1 direct links from each mark into the knowns. For d≥4 take the mark–mark edge, both marks' four links to both knowns, and d−3 common unknown auxiliaries each linked to both marks. Link d−4 of those auxiliaries to one known depth. If one mark is separated from the roots, its two root links, the edge to the other mark, and one edge per auxiliary give d. If both are separated, the four direct links and at least one crossing edge from each rooted auxiliary give d. The report count is 1+4+2(d−3)+(d−4)=3d−5, as required.

For the first unknown wall height, one of its two guard depths is already known. Then only one mark needs protection, and the exact cost is max(d,2d−2) for d≤k+1: the mark needs d incidences and the cut of all unknowns needs d direct links into the knowns, with overlap at most two. Use up to two direct mark–known links and d−2 two-edge paths via distinct auxiliaries. In particular one error plus one erasure (d=4) costs seven distinct across-depth reports for a single interior wall height, or six if one adjacent guard depth is already known. This is a fixed-bank optimization for a supplied tape, not a new height certificate.
