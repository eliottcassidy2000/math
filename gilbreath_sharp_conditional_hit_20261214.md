# The exact worst reset law under conditional central coverage

[Euler’s conditional central-hit bound](https://github.com/eliottcassidy2000/abstract-structures/commit/c4083c78616e56f6c4e23cf21ce3823c149f0f62) replaces iid assumptions by a condition along the actual interval history. That condition has an exact extremal law: replace dyadic width bands by the successive inverse thresholds of the *integer* shrink map. The worst process attains the bound with actual fold drivers, not just in a relaxation.

Take a step-two rail of heights in [0,C]. While its radius is r>0 and center is m, suppose that conditional on every past, the next driver hits |e−m|≤floor(r/2) with probability at least αr/(C+1), for 0<α≤1. No independence or stationary marginal is assumed.

Define the critical radii by

    a_0=1,   a_(j+1)=ceil(4a_j/3).
    a = 1,2,3,4,6,8,11,15,20,27,36,48,64,86,115,154,…

Let R=floor(C/2), J=max{j:a_j≤R}, and let G_j be independent geometric variables on {1,2,…} of parameters p_j=αa_j/(C+1). The reset time from **any** entrance is stochastically at most Σ_(j=0)^J G_j, and equality in law is attained by one valid history-dependent fold process. If R=0 no reset steps are needed.

## Exact bands and exact extremizer

For e inside the interval, the folded height set remains a step-two rail. Its maximum is r+|e−m|, and its minimum is that integer mod 2: the closest available point is the driver or one away. Thus its exact radius is floor((r+|e−m|)/2). A hit takes r at most to f(r)=floor(3r/4). In the band [a_j,a_(j+1)−1], f(r)<a_j because a_(j+1) is the smallest integer with f(a_(j+1))≥a_j. So **one hit leaves a critical band**, and its conditional chance is at least p_j. Nonhits can also leave, and skipped bands cost no time.

From any past at band entry, residence time is stochastically bounded by G_j, by multiplying the conditional failure bounds. Induct down the bands for the bound by the independent sum: conditional on the exit history the future is dominated by the fixed lower-band sum; then average the first residence time against that same independent bound. This requires no independence of the real hits.

For equality start at radius a_J. At radius a_j use driver 0 with probability 1−p_j and m+floor(a_j/2) with probability p_j, using fresh coins for these choices. Zero is the identity and is outside the hit window since m≥a_j>floor(a_j/2). The chosen hit driver lies in [0,C], and f(a_j)=a_(j−1) for j≥1 (and f(1)=0). Thus the radius spends independent geometric times at exactly those levels; the process meets the conditional condition with equality at every live state. This is an adversarial scale clock, not an iid driver histogram.

## Exact constants and tails

For finite C the largest expected reset time is exactly

    (C+1)/α · Σ_(j=0)^J 1/a_j.

The universal normalized constant is the convergent series A=Σ_(j≥0)1/a_j=2.7300363486…; after a_J the remaining tail is at most 4/a_(J+1). In particular the earlier bound of 6 can be replaced by the optimal constant under the same hypothesis.

Write q=1−α/(C+1). The reset tail is at most

    q^n · Π_(j=1)^J a_j/(a_j−1).

This holds for every n≥0, and the extremizing process has this asymptotic at fixed C as n→∞. Indeed condition on the sum Z of all geometric times except G_0; the conditional tail is min(1,q^(n−Z)), and E q^(−Z) is the displayed product. The infinite product converges (about 7.899491). As C→∞ with α fixed, the sharp normalized time converges in distribution to Σ_(j≥0) E_j/a_j, with independent mean-one exponentials E_j. Finite-dimensional geometric limits and the summable mean tail suffice; this is not the particular adjacent-driver Brownian limit.

**Deterministic interface.** A proof on one prime tape would need a bound on the waiting time for one hit in each critical band, not three hits in each dyadic band. If band j is never entered or has certified waiting time ≤w_j, then reset takes at most Σw_j. Neither this theorem nor the [uniform Markov nonreset example](https://github.com/eliottcassidy2000/math/commit/ddab6dbed0afbc63fcbca81f104655fd57448324) supplies those actual-prime hit certificates.

The [replay](https://github.com/eliottcassidy2000/math/commit/c73e38a023a4362607f840bc25bd6e4da492c50d) checks the exact integer update in 1,146,025 central-window cases, and records the critical radii and summable tail estimates.

**Archive transfers.** The [Berggren parity charts](https://github.com/eliottcassidy2000/math/commit/f852add9de253bbf71d9aa6cd2a534207f30b2e2) motivate constructing states from an inverse branch rather than guessing forward radii. The [mixed Rule 30 row-bank census](https://github.com/eliottcassidy2000/math/commit/8da4f580943fa417681a9eacaba6684e2ebe1e38) separates a finite exceptional structure from an asymptotic dyadic pattern; here the smallest bands determine a large fraction of the constant. The [Vitali multi-far strategy](https://github.com/eliottcassidy2000/math/commit/3ad3669c64222243fef18f43e5b76c3855a04812) suggests using nonoverlapping geometric windows when a global independence substitute fails; here the windows are exact radius bands. These are transfers of proof moves, not claims of identical problems.
