# Heterogeneous Cartesian shore online multicover is exactly a covering knapsack

Follows [Weil's equal-shore formula](https://github.com/eliottcassidy2000/math/blob/b25d6bba86b43da3a1eac661bcbc65c4eea144f3/research/weil-cartesian-shore-multicover-online-offline-all-erasure-budgets.md), extending [the two-shore counterfamily](https://github.com/eliottcassidy2000/math/blob/7e2dfdf3624c8374cd170c54944b4f1d3280c9a1/research/riemann-jordan-online-offline-multicover-two-shore-separation.md).

Let shore i contain k_i named queries. Each register chooses exactly d_i names from each shore independently, 1<=d_i<=k_i. Write a_i=k_i-d_i. For any set of successes s_i, the minimum coverage over all registers is exactly sum_i max(0,s_i-a_i). If q-fold coverage is required and e announced erasures allowed, assume q+e<=sum d_i.

Define the covering knapsack F(B)=min_{I : sum_{i in I}d_i>=B} sum_{i in I}a_i. Then the optimal online number of successes is

    M_q(e)=q+F(q+e).

Upper: choose one optimum I for the target q+e. Exhaust its shores in any fixed order until actual minimum coverage reaches q. At most e erasures remove at most e capacity units from the selected shores. The total number of successes is q plus at most sum_{i in I}a_i, including partial activation of the final shore.

Lower: the adversary lets the first a_i attempts on each shore succeed, but for any subsequent attempt erases it whenever any of the global e erasures remain. Call a shore activated as soon as any capacity-stage name is attempted (including a failed attempt, even when a_i=0). Every activated shore pays a_i successes. No useful coverage can arrive until the e erasures have been spent, and every erasure consumes a capacity-stage name in an activated shore. At stopping, at least q useful successes plus e erasures required the activated shores to have total capacity at least q+e. Hence their activation bill is at least F(q+e). Any partial activation elsewhere only increases the total. Equality follows.

This proof handles adaptive interleaving and unbalanced capacities. Equal a_i and d_i recover Weil's r+(k−d) ceil((r+e)/d). With common d but arbitrary a_i, take the ceil((q+e)/d) cheapest shores. For genuinely heterogeneous capacities, fee-to-capacity greedy may fail: d=(5,4,4), a=(6,5,5), target 8. The cheapest ratio selects 5 then 4 for fee 11, the two middle-capacity shores cost 10.

The exact offline cost is
    K_q(e)=q+ max_{z_i in [0,d_i], sum z_i<=e} min_{I: sum_{i in I}(d_i-z_i)>=q} sum_{i in I}a_i.
Erasures beyond d_i are never useful to the offline adversary, and the optimizer buys only the fees of shores with positive residual contributions. No uniform balanced-deletion claim for unequal fees/capacities.

For t silent corrupt tuples and e erasures, if every register has >=2t+e+1 physical names, the previously proven exact correction rule gives
    optimal attempts = e+2t+1+F(t+1+e).

This also exposes a complexity distinction: in the *succinct binary shore-description input* with q variable, determining F is weakly NP-hard (subset sum: d_i=a_i equal the positive item sizes; F(B)<=B iff a subset sums to B). Pseudopolynomial DP over capped total capacity B gives O(number_of_shores * B) arithmetic operations. The hardness is not a lower bound for explicitly expanded register supports or constant q,e. Thus the geometry is exactly as hard as covering knapsack, not an arbitrary adaptive minimax tree.

Replay: 270 seeded heterogeneous shore games, 55,611 memoized states, q chosen uniformly within total capacity and e up to 3 under feasibility. Full support-game recursion over aggregated success/erasure counts agrees with formula in every case.

## Three archive transfers

* [Seven-column Frankl witness signature knapsack](https://github.com/eliottcassidy2000/math/blob/901da99f8c680f7900fc15b0fcdfeaeb83722a50/05-knowledge/results/nemenyi_frankl161_seven_column_signature_dp_exclusion_20261211.md): each inactive trace pools forced join signatures with cheap/expensive costs; here each shore pools reader names and the exact fee is incurred before capacity appears. The Frankl relaxation remains only a bound on its own family.
* [Prime-second-cycle explicit-size gluing](https://github.com/eliottcassidy2000/math/commit/165441ea6d49e8587803774553e1935a38d21b99): a prescribed total size creates a knapsack problem rather than freely selecting local phases; the current target is q+e capacity rather than q alone.
* [Literal two-batch threshold local-chain knapsack](https://github.com/eliottcassidy2000/math/commit/8e710302e26bc380a75951ff5fc7606fe74755eb): feedback planning can collapse to an additive per-chain state; the Cartesian product gives the exact online collapse here, despite adversarial scheduling.

No prime adjacency, unlabelled tournament reconstruction, or shtuka existence claim.
