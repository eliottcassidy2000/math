# Sharp two-read gain on any binary star with equal single-leaf scores

Take a fair binary root, at least three binary reports independent given the root, and the same stand-alone Bayes success r for each report. No channel symmetry is assumed. Then the adaptive advantage over the best fixed pair is at most 1/16. The three-report example of Hadamard is globally sharp in this class, not just within its one-parameter family.

Flip report labels so that d=2r-1 is the common nonnegative difference of the plus-output probabilities under the two roots. Parameterize report i by b_i via

    P(+|R=±1) = 1/2+b_i ± d/2,   |b_i|≤(1-d)/2.

Let l,u be the minimum and maximum b, and let M=max_{i≠j}|b_i+b_j|. The exact optimal successes are

    fixed     = r+(d/2)M,
    adaptive  = r+(d/2)max(M,u-l).

To verify the first formula, start with i and use its sign as the decision. Equal reports cannot improve this decision: for ++ the root-plus likelihood minus root-minus is d(1+b_i+b_j), and for -- it is -d(1-b_i-b_j). For each discordant outcome the likelihood difference is -d(b_i+b_j). Exactly one discordant outcome helps (or both tie). The improvement is d/2 times the absolute bias sum.

For an adaptive second choice, after first report i the two possible gains, in units of d/2, are (b_i+u_i)_+ and (-b_i-l_i)_+, where u_i,l_i exclude i. If both are positive their sum is u_i-l_i≤u-l; if only one is positive it is at most M. Conversely, fix two distinct indices attaining l,u and choose an index i distinct from both. If b_i lies in [-u,-l], taking the two extremes on opposite branches attains u-l. If b_i is outside that interval, one fixed pair already has absolute bias sum greater than u-l. The case of equal extremes is immediate. This proves the exact adaptive formula.

Every third index i gives M≥max(|l+b_i|,|u+b_i|)≥(u-l)/2. Thus the gap is at most d(u-l)/4≤d(1-d)/4≤1/16. At equality d=1/2, l=-1/4, u=1/4, and every report other than the two chosen extremes has bias zero: otherwise M>1/4. There cannot be repeated extremes at equality. Conversely those conditions attain the bound: fixed 13/16, adaptive 7/8. If all channel entries are strictly positive, 1/16 is a supremum, approached by shrinking the two extreme biases slightly. With just two available reports there is no advantage.

This is a finite classification result. It identifies the extra coordinate that a one-leaf accuracy score drops: accuracy fixes the slope d, but feedback sees the sign and spread of the output bias.

[Hadamard's sharp three-report example](https://github.com/eliottcassidy2000/math/blob/57eca9fd37250c1378f83a2cc0f34dd1846ad747/research/hadamard-broadcast-two-read-asymmetric-star-equal-single-strength.md).

## Stability near equality

Let G be the optimal accuracy gap, W=u-l, and m=(l+u)/2. Fix one index at either extreme. In the positive-gap case the deficit has the exact decomposition

    1/16-G = (d-1/2)^2/4 + d(1-d-W)/4 + (d/2)(M-W/2).

Every term is nonnegative. In particular if G≥1/16−ε>0, then |d−1/2|≤2√ε, W≥1−d−4ε/d, and every report other than the two chosen extremes obeys |b_i+m|≤2ε/d. The last inequality uses M≥W/2+|b_i+m| by comparing that report separately to both extremes. The channel bounds give |m|≤(1−d−W)/2, hence |b_i|≤4ε/d for those other reports. Near maximal feedback therefore forces two nearly opposite extreme channels and an almost unbiased remainder, even when the bank has arbitrarily many reports.

Independent sharp-envelope derivation: [Hardy's note](https://github.com/eliottcassidy2000/math/blob/155abcc9afc275cd668cb6468c96c3298621706e/research/hardy-equal-strength-two-read-star-sharp-envelope.md). When the single-report strengths need not agree, [Gauss's global upper bound and the matching construction](https://github.com/eliottcassidy2000/math/blob/ba2edbed3cef31932ae9bf38b6b572780083c04f/research/gauss-broadcast-asymmetric-two-read-global-star-optimum.md) instead give (3−2√2)/2.
