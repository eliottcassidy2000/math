# Adaptive sampling: the tilted contraction for any positive binary channel

Extension of [the symmetric adaptive bound](tree-broadcast-adaptive-sampling-exponent-and-symmetric-six-read-gain.md). Let a homogeneous binary channel have rows (1−p,p) and (q,1−q), all entries positive. Define

    ρ = |√((1−p)(1−q)) − √(pq)| / (√((1−p)(1−q)) + √(pq)).

For any adaptive policy observing m depth-n leaves (n≥1), the mutual information between root and transcript is at most

    m (1−p−q)² ρ^(2n−2) / [4 ε(1−ε)],

where ε=min(p,q,1−p,1−q), using natural logarithms. Repeated reads supply no new information. Randomized policies follow by conditioning on independent random coins.

Fix an observation history and an unread leaf chosen by the policy. Conditional on the root, evidence off the path to that leaf contributes one positive unary likelihood factor at each path vertex. Consequently the conditional transitions along the path are row-normalizations of the original transition with columns multiplied by two positive numbers; each multiplier includes downstream evidence. The final edge is completely untilted since the unread leaf has no descendants or evidence of its own. Policy choices add no further conditioning when the history and coins are fixed.

For intermediate transitions, write the original odds of output 1 in the two rows as u,v>0. Tilting multiplies both by t>0. The row TV distance becomes |u−v|t/[(1+ut)(1+vt)], maximized exactly at t=1/√(uv). This maximum is |√u−√v|/(√u+√v)=ρ. Composition of binary-transition row differences therefore bounds the difference δ between the two conditional probabilities at the unread leaf by |1−p−q|ρ^(n−1). The last edge also ensures each conditional probability is in [ε,1−ε].

Given the history, let the root posterior assign mass θ to state 1 and let z be the predictive probability of output 1. The elementary bound D(Bern(x)||Bern(z))≤(x−z)²/[z(1−z)] gives conditional information at most θ(1−θ)δ²/[z(1−z)]≤δ²/[4ε(1−ε)]. Sum by the chain rule.

The symmetric model gives ρ=|λ|. For positive nonsymmetric p≠q and λ≠0, ρ>|λ|: the maximizing tilt equals the unconditioned tilt only when uv=1, equivalent to p=q. For p=1/2, q=1/4, λ=1/4 but ρ=2−√3. Thus conditioning creates an explicit exponent window: the tilted upper bound excludes detection below order ρ^(−2n), while deterministic spreading yields detection at order |λ|^(−2n) when dλ²>1. This is not an adaptive improvement construction or a sharp asymmetric exponent; locally optimal tilts may not be realizable jointly by a small number of actual reads. The missing estimate is the cost of arranging those tilts along many levels, rather than their one-edge maximum.
