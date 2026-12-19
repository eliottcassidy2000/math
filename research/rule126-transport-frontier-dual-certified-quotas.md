# A dual certificate for every point on the Rule 126 transport frontier

2026-12-19. [Hadamard's rightmost-quota solver](https://github.com/eliottcassidy2000/math/blob/86490627c14ea11e1d4e79e74f594f769e37b610/research/hadamard-rule126-transport-frontier.md) finds the least stationary mass to surrender at a given displacement cap. Here is an exact lower-bound certificate for that answer, including unequal deadlines. It uses only integer prefix inequalities and does not add any new claim about the Rule 126 orbit or Rule 30.

Number columns 1 through n. Let z_j be surrendered capacity, 0≤z_j≤c_j, and let each deadline impose an interval quota

    sum_(l<j≤r) z_j ≥ q_(l,r).

For each quota include an arrow l→r of weight q_(l,r) on the n+1 prefix vertices. For every j include j−1→j of weight 0 and j→j−1 of weight −c_j.

**Exact certificate.** The minimum possible total surrendered mass is the largest weight of a path from 0 to n. A positive-weight directed cycle witnesses infeasibility. Otherwise a simple path of at most n edges attains the largest weight. If the chosen path uses quota arrows and some backward unit arrows, its certificate reads

    surrender ≥ sum of those quotas − sum of those backward capacities.

This is a sometimes-overlapping interval packing: taking overlapping positive quotas without charging the backward capacities can overstate the bound, but forbidding overlap can understate it.

**Proof.** With P_j=Σ_(i≤j) z_i, every arrow u→v is the inequality P_v≥P_u+weight(u→v). Telescoping proves the path lower bounds and cycle obstruction. Conversely assume no positive cycle. Every vertex is reachable from 0 by the zero forward arrows, and longest path weights D_j from 0 are finite: deleting a cycle never decreases weight. We have D_0=0 and D_v≥D_u+weight on every arrow. Set z_j=D_j−D_(j−1). This is an integral feasible choice attaining D_n, with no separate rounding proof needed. Recovering a longest simple path gives a certificate whose arithmetic can be checked without solving the transport problem.

For example, intervals (0,2] and (1,3] each have quota 2, with capacities (2,1,2). The disjoint-interval bound gives only 2. The path 0→2→1→3 gives 2−1+2=3, attained by z=(1,1,1). For a Rule 126 cap h use the quotas in the linked paper, then add the baseline number already forced to move. The proof also applies if different deadlines yield different right endpoints, provided the corresponding transport problem has the same residual prefix criterion. This separates the concise lower-bound witness from the greedy reconstruction of actual matches.
