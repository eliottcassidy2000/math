# Pay for the whole shallow path bill: twice the depth range

Start with the [atlas's marked sibling code](https://github.com/eliottcassidy2000/abstract-structures/blob/3a41075f89f59961075d9dab0c16797de1778431/cards/marked-ray-escape/gilbreath-path-triangular-sibling-code.md) and the [span-budget all-route bound](https://github.com/eliottcassidy2000/math/blob/be500b0b73e15d3ad5111e205f4cb0c510ee4be7/research/gilbreath_typical_origin_all_direction_shallow_toll_20261214.md). Rather than mark half the sibling heights and charge them at the largest depth, price the whole bill jointly. This doubles the allowed log-log depth coefficient at a fixed power of log-height toll.

Put L=log X, l=log log X, d=floor(kappa*l). Fix beta>=0, kappa>0 with gamma=beta+(kappa/2)log 2<1. For all but O_{beta,kappa}((X/L)log(l)/l) prime origins in [X,2X], **every depth-d route pays more than d L^beta** in actual half-gap sibling heights. It follows that no such origin with starting height <=1+d L^beta contributes above one to any descendant at depth at least d. These are bulk assertions, not controls on exceptional origins or large starting heights.

## Exact entropy gain

Fix the d directions of a path. The list of its d nonnegative sibling heights, if their total is <=T, has at most binom(T+d,d) possibilities. During reconstruction, update t introduces exactly one new top entry and its sibling height is an extreme-variable fold of depth t−1. Given the previous top interval and the named height it has at most 2^(t−1) inverse choices. Thus the total branching from all d added gaps is

    binom(T+d,d) * 2^[d(d−1)/2].

The triangular exponent, rather than d^2, is the gain. For T=floor(d L^beta), the logarithm is <= d[(beta+(kappa/2)log 2)l+O(1)]. Fixing the starting gap and directions costs no hidden extra inverse factor. The bounds allow zero sibling heights and paths that turn in either direction.

## Transfer to primes

As in the cited all-route proof, compare n=ceil(l^3)-gap packets, divided span S=ceil(n L l^2). Select origins greedily at spacing >2d from the d-trimmed interior, so their route supports are disjoint. If at least 4s bad origins occur, with s=d*ceil(8n log(l)/((1−gamma)ld)), select s/d bad paths and reconstruct all s added endpoints by the total-bill bound. Indeed (s/d)(2d+1)<=3s for d>=1, so there is room for that greedy selection. The n−s free gaps (including seeds) share the physical span S; choices of origins and directions contribute exp(O(n)). Hence the log number of candidate words is <= (n−s)(l+2log(l))+s gamma l+O(n). The cited short-span prime-tuple sieve denominator has logarithm >= (n+1)(l−3log(l)−o(log(l))), so the short packets with >=4s bad origins have at most X exp(−n log(l)) starting primes. Overlong packets number O(X/(L l^2)) by summing actual spans, and double counting the n−2d interior windows per origin gives the claimed exceptional set bound. No independence of siblings or of routes is assumed.

The [finite replay](https://github.com/eliottcassidy2000/math/blob/a290fb78a05fbed7b88e90d8c88197b28d521607/research/gilbreath_typical_origin_full_bill_entropy_20261214.js) checks the integer-bill bound for directions, caps and positive words of total span at most 14. It does not test analytic asymptotics. The span sieve can still miss the same exceptional sequence of wall origins, and this does not imply that the potentially dangerous seed heights are below our budget.
