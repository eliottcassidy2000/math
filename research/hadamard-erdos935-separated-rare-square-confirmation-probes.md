# Rare-square confirmation probes with a required separation

Extend [the rare-square probe scheduling law](https://github.com/eliottcassidy2000/math/blob/73429bba9a288acfa090f317801178ea97850cdd/research/cauchy-erdos935-rare-square-optimal-width-probes.md) by requiring r positive reads separated by at least δ>0 in log-width, rather than counting near-duplicate confirmations. This is for the single-pulse rare-event coefficient, or a fixed higher-layer cluster pulse as in that note.

## Exact adaptive schedule

Let q=k−r+1 and D=(r−1)δ. For L≥D the optimal coefficient is

    exp(−D) F(q,L−D),
    F(1,H)=1,  F(q,H)=1+(q−1)(1−exp(−H/(q−1))).

It is zero if L<D. The first hit of any successful design must occur among the first q probes on the all-negative branch and by L−D. Conditional on that hit the remaining life is independent Exp(1); success cannot occur unless the life is at least D. The single-hit optimum on [0,L−D] is F(q,L−D). To attain the bound, search on an equally spaced list on that contracted interval and after the first hit confirm at increments δ. This uses at most k reads, does not assume independent confirmations, and allows pointless extra search probes to be omitted in the zero-length case.

## Exact coefficient of any fixed schedule

For each starting probe index i, repeatedly choose the first subsequent probe at least δ after the preceding chosen time. If there are r reads, call the last time b_i. The finite b_i form a prefix and are nondecreasing since the first-eligible successor map is monotone. Every successful pulse covers one of these greedy windows [t_i,b_i], because no other r-read continuation from t_i ends earlier. A pulse covering two greedy windows covers every intervening one, so the fixed coefficient is

    Σ_i exp(−(b_i−t_i)) − Σ_i exp(−(b_(i+1)−t_i)),

where both sums use only existent windows. This formula accounts for overlap exactly, including equal b_i.

For three fixed reads and two confirmations, no pair exists when L<δ. For δ≤L<2δ the optimum is exp(−δ): at most one inclusion-minimal greedy window exists. For L≥2δ the optimum is 2exp(−δ)−exp(−2δ): if the two adjacent gaps a,b are both at least δ the union reads exp(−a)+exp(−b)−exp(−(a+b)), strictly decreasing in both gaps, and otherwise there is at most one minimal window. Thus the best three-read fixed schedule stops improving once the horizon is 2δ, while the best adaptive coefficient is exp(−δ)(2−exp(−(L−δ))) and still strictly increases.

For an a-mark cluster, use its rate-a pulse: replace L and δ everywhere by aL and aδ, then divide the coefficient by a!, in the same actual-start rare-event range as the cited result. The claim is for fixed budgets and schedules in the limiting pulse model, not a pointwise #935 result.
