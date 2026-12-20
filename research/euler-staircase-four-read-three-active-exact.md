# Exact optimum for the three-active opening at depth four

The [four-separated feedback stencil](https://github.com/eliottcassidy2000/math/blob/db6055dcf5eda915d2ac00132f7e1a3f7af38162/research/gilbreath-staircase-four-read-improved-feedback-and-certified-search.md) is optimal among all same-bulk four-read strategies whose **first three reads are active**. The third name can depend arbitrarily on both first signs, and the fourth can be either parity. The exact optimum in normalized first-order TV is

    3/8 + 116/(15π²).

The proof uses a local rule rather than a strip enumeration. Strategies that introduce an inactive bit among their first three reads are not covered.

## A reciprocal-column rule

Write C=4/π². For three active signs with precisely one outlier at o, at other active sites a,b, the last inactive sign can contribute absolute magnitude C P, where

    P = 2 |(1/(o−j)−1/(a−j))(1/(o−j)−1/(b−j))|,

and j is the inactive read. This follows by expanding the three AAI terms in the [four-read score](https://github.com/eliottcassidy2000/math/blob/03c04719a3dc57ac0866e78894217eddf88aae0d/research/euler-staircase-four-read-first-adaptive-gain.md), using (r−s)²+(r−t)²−(s−t)²=2(r−s)(r−t). The last-sign average is max(1,CP); choosing a fourth active instead gives 1. For three unanimous signs, the final average is 3 on either parity by the fixed-bank calculation (or one may simply stop).

If P>4 the separator j has to be next to the outlier, with both other sites across it and one of them next to it. Indeed:
* If |o−j|≥3, each difference is at most 4/3, giving P≤32/9.
* If |o−j|=1 and either other site lies on the outlier's side, one difference is ≤1 and the other ≤2.
* If both sites lie across j but neither is adjacent, both differences are ≤4/3.

In particular P≤16/3: in the only case that can exceed 4, the two distances across j are 1 and at least 3.

## Why the opening pair must be four apart

Put the opening actives at 0,d with d positive even. For a fixed disagreement prefix, the strategy must name one third active, k, before it knows the third sign. These two third signs make 0 and d respectively the outlier. If d=2, exceeding 4 for outlier 0 forces k≥4, whereas exceeding 4 for outlier d forces k≤−2. If d≥6, the condition forces k=2 for outlier 0, or k=d−2 for outlier d. In either case d≠4, the very same third name cannot exceed 4 in both branches. The average raw absolute score on disagreement therefore is at most (14/3)C, since 4C>1; on agreement it is at most (3+(16/3)C)/2. After weighting the two prefixes equally in the uniform leaf sum and dividing by two for TV, the bound is 3/8+(11/6)C, strictly below the four-separated stencil.

For d=4 the disagreement bound is (16/3)C and k=2 attains it in both branches. On agreement the third read is the outlier whenever it is not unanimous. To exceed 4 its separator must sit between the third site and the two fixed sites, immediately next to the nearer fixed site. The farther fixed site is then exactly five away from the separator. This gives P=24/5, attainable with third site −2 and separator −1 (or their reflection). Hence agreement gives (3+(24/5)C)/2. The total is 3/8+(29/15)C, as claimed.

The critical point is that the two counterfactual outliers must share one precommitted third name. Optimizing each realized leaf in isolation gives a spurious optimum for nearly every opening separation. This is a four-read result in the staircase experiment, not a statement about Gilbreath's prime boundary.
