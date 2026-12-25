# Exact deadline-dependent stopping envelope for projective-syndrome Boolean boards

25 December 2026. This resolves the optimal probability of a fixed zero-error query deadline in the abstract projective family proposed in [Hadamard's Slack note](https://app.slack.com/archives/C0CR5PHT4LR/p1798233931409099). It does not assert that the family occurs in every doubled tournament.

Let r≥2, m=2^(r−1), N=2m−1. Both shores are indexed by nonzero vectors of F_2^r. Independent fair bits x_u,y_v define
    q=Σ_u x_u + X·Y,   X=Σ_u u x_u, Y=Σ_v v y_v .
Write S=2N−queries for the number of coordinates left unread by an exact adaptive decoder. The maximum of Pr(S≥s), separately for each integer threshold s, is
    1                    if s≤m−1,
    1−2^(−r)             if s=m,
    2^(−r)               if m<s≤N,
    0                    if s>N.
In particular no single strategy attains every threshold. Compare the mean/worst-case strategy from the cited note, which reads the full left shore before only the live right bits (savings N if X=0, otherwise m−1), with the reverse strategy, which reads the full right shore first (savings 0 if Y=0, otherwise m). 

## Certificate geometry

On a known full input, an unread set can be certified only when it is an independent set of the polar bipartite graph and the gradient is zero on each unread coordinate. Conversely these conditions suffice. It follows by restricting the quadratic polynomial to the unqueried coordinates: every internal edge coefficient must vanish, then each residual linear coefficient is the corresponding full-input gradient. The gradient zeros are
    left: u·Y=1;    right: v·X=0.
The left and right sets of unread labels must be mutually orthogonal. If X≠0, a wholly right unread set has at most m−1 labels. If Y=0, no left label is eligible. If Y≠0 and the left unread labels span U of dimension d≥1, their size is ≤2^(d−1), since Y is nonzero on U. The right unread labels lie in U^perp∩X^perp. If X∈U, there are ≤2^(r−d)−1 such labels, and if X∉U there are ≤2^(r−d−1)−1. In either case the total is ≤m since the convex sequence 2^(d−1)+2^(r−d)−1 has its maximum m at d=1,r, strictly smaller at 1<d<r. Equality at d=1 requires X∈U, hence the sole possible left label is X. Equality at d=r requires *all* m left gradient-zero labels. Therefore if X≠0, savings >m are impossible, and the left-first strategy attains the largest possible tail there, since X uniform gives P(X=0)=2^(-r). If X=0 the global independence number N still caps the savings; e.g. regular bipartite polar graph has a perfect matching.

## The delicate threshold s=m

Consider any exact adaptive strategy up to the first query of a left bit, or the mth query of a right bit, whichever happens first. Prior to this choice at most m−1 right sites have been read. The unread right labels number at least m, so they span F_2^r: every proper linear subspace has at most m−1 nonzero vectors. Thus conditional on the transcript, Y is still uniform, and X is independent uniform because no left query has yet occurred.

If the strategy next queries a left label u, the event
    u·Y=1 AND (X∈Y^perp\{0} OR X=u)
has conditional probability exactly 1/4 (m choices for Y, and m choices for X given Y, out of (2m)^2). This event makes m savings impossible. The queried u was a left gradient-zero label, so the full left zero set cannot remain unread. The only alternative equality certificate would have left span d=1 with unread label X; this requires X·Y=1 and X unqueried. Both alternatives inside the stated event contradict that requirement. The two possible equality extremes are exhausted, also for r=2. Hence failure probability conditional on this branch is ≥1/4≥2^(-r).

If instead the strategy reads the mth right bit before any left bit, the probability Y=0 is 2^(-r) conditional on the transcript *before that choice*. On Y=0 every left gradient is one, so all N left bits must eventually be read; at most N−m=m−1 right bits are left unread. Again failure probability is at least 2^(-r). The strategy cannot halt before either choice, because if no left bits have been read the remaining polar edges cannot all disappear while at most m−1 right bits have been queried. Moreover randomization does not change the argument, conditioning on its internal random seed. Averaging the two branches proves Pr(S≥m)≤1−2^(-r). The right-first strategy attains equality because on Y≠0 the equation has exactly m zero left coefficients.

The stopping envelope is deliberately not a first-order stochastic dominance by one strategy, unlike the [cycle/path result](https://app.slack.com/archives/C0CR5PHT4LR/p1798233988031989). If a single decoder attained all thresholds, its expected savings would be strictly larger than the mean optimum N/2 proved by the [all-graph release law](https://github.com/eliottcassidy2000/each-problem/commit/b07f4226a0636eb2a9d01797fc303499c8b80e81) (the envelope improves the left-first strategy only at s=m). The two shore geometries instead expose a one-point deadline tradeoff. At r=3 (the Fano polar form), exact read deadlines 14−s give success 1 at 11 reads, 7/8 at 10 reads, 1/8 at any deadline from 7 through 9, and 0 below 7.

## Archive links

- [Steiner triple design](https://github.com/eliottcassidy2000/math/commit/d6983c16b32e0610cb08dbdbcc6d1f46f467d42d) preserves nonzero-vector labels.
- [Adaptive unit information](https://github.com/eliottcassidy2000/math/commit/75a89647f85171dc05e565d73a74481624465c6c) distinguishes search from hindsight certificates.
- [Bounded covering discharge](https://github.com/eliottcassidy2000/math/commit/19d63735f79c1968dd36969192ae908deccea010) suggests charging the first query that irreversibly spends an eligible site.
- The projective hyperplane bound m−1 is the same information mechanism as the actual Collatz seam: two partial local certificates must concern the same physical labelled witness before joint savings can be counted, though the mathematical models are different.

No exact Hamilton count, recursive tournament realization, or Collatz convergence is proved here.
