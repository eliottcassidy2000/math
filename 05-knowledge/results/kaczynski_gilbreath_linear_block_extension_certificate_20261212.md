# A large right-edge budget certifies a linear block of arbitrary gap appends

2026-12-12. Combines [Cauchy's parallel maximum drain](https://github.com/eliottcassidy2000/math/commit/558b8913caef49f59db45a31db870d4363f32727) with [Shannon's right-edge budget](https://app.slack.com/archives/C0CR5PHT4LR/p1797061594439879) and the [marked Pascal decoder](kaczynski_gilbreath_right_edge_sparse_pascal_obstruction_20261212.md). Unlike applying the one-append budget repeatedly, the loss is linear at a dyadic block length. It certifies every permitted continuation of a given finite prefix, not a uniform budget theorem for the primes.

Let the old right edge have n readings, all <=M, and let it be binary from time h onward with S ones in that suffix. Append arbitrary normalized gaps in [0,M]. After j appends define the new right-edge trace y^(j); the old is y^(0). If S>=j(M−1), the following hold:

1. All j newly generated right edges have a joint binary onset T at or before n. By this onset no more than j(M−1) old ones have been spent.
2. The j-th new edge has at least

       ceil((S−j(M−1))/2^popcount(j))

   binary-suffix ones from time T onward.

Consequently, for every k>=1, if

    S >= (k + max_{1<=j<=k} 2^popcount(j)) (M−1),

then **every** right edge throughout the next k appends has completely filled acceptance interval [0,1+sum of its readings]. In particular, for a dyadic k>=2, S>=2k(M−1) suffices to certify and retain reverse completeness for k arbitrary appends. The old edge is complete as well, since every reading is <=M and its terminal binary suffix has at least M−1 ones. An existing verified left edge can therefore be extended by all k apices without knowing any of those k normalized gaps individually.

## Drain in parallel, charge ones not clock time

Appending a new gap chooses y^(j)_0 and gives y^(j)_(t+1)=|y^(j)_t−y^(j−1)_t|. For the first n common times the j new traces are a width-j forced strip with the old edge as drive. At time h all cells are still <=M. A drive one at time s forces the full current strip maximum m>=2 down to m−1 by time s+j, by Cauchy's restart bound: realize the binary drive as a Pascal tail, and apply maximum rigidity once every mutable cone sees a nonzero binary seed. Taking the first available one at each restart, a drop consumes at most j old ones (there are only j drive positions from s to s+j−1). If the starting suffix has j(M−1) ones, each of the at most M−1 drops can run to completion before the finite drive ends, since with j ones still available the j-th such position cannot precede s+j−1. This proves T<=n and the spent-one bound. After T all traces stay binary up to the end of their own edges, by induction through the shorter parent edge at each step.

## Recover old ones from the last new edge

In this joint binary region y^(j−1)_t=y^(j)_t XOR y^(j)_(t+1). Iterate j times: each old bit is the XOR of the new edge bits indexed by t+r with r a submask of j. This is the binary Pascal multiplication matrix with exactly 2^popcount(j) taps. The t-range [T,n) requires no padding, because the new j-th edge extends to index n+j−1. Each new 1 can account for at most that many old ones. At least S−j(M−1) old ones remain, proving the lower bound. At a dyadic j the two taps are just 0 and j; applying the one-append density factor j times would miss this exact cancellation.

Finally, a binary suffix with at least M−1 ones is reverse-complete through radius M: the preimage interval grows backward from [0,1] by one for every 1. Every earlier reading is <=M and hence at most the already accumulated radius, so its preimage still starts at zero and increases the endpoint by that reading. This gives the stated full acceptance interval. Apply this separately for j=1,...,k, and include the old j=0 edge. The dyadic maximum tap count for 1<=j<=k=2^a is k, attained at j=k−1 (also true at k=2).

No prime distribution premise entered the theorem. For true primes the hard targets are still to obtain fresh large binary-suffix budgets at enough prefix knots, or to replace those budgets by a different marked certificate where they are thin.
