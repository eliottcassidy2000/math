# A weak maximal argument sharpens the all-width square-loss cutoff

Combine [Euler's truncated second-moment estimate](https://github.com/eliottcassidy2000/math/blob/1345db0bd1ecbd63463dfeaf537cf47a4050a04d/research/euler-erdos935-maximal-square-second-moment.md) with the [all-width factorial-moment bound](https://github.com/eliottcassidy2000/math/blob/975dba5bc6c9c04ee43337ca45ce4411808959d7/research/erdos935-maximal-square-loss-factorial-tail.md). One can eliminate the union over widths for primes above the truncation threshold, even when the CRT calculation below the threshold still uses dyadic widths.

For fixed β,η>0 and integer r≥2, uniformly for X^β≤K≤X, the number of starts X≤n<2X with repeated-prime log loss B(n,k)>η k at some width K≤k≤X is

    O_(β,η,r)(X/K^r + X^(r/(r+1)) (log X)^(1/(r+1))).

For r=2 the cutoff term loses only a cube root of the logarithm, rather than a whole logarithm. The result concerns the large-square exceptional count, not pointwise #935.

## Why the large-prime part need not be union-bounded

Fix a threshold Y and let f(m) sum v_p(m) log p over p>Y with v_p(m)≥2, restricted to X≤m≤3X. Since p>k occupies at most one site in a length-k block, the portion of B(n,k) from p>Y is at most the interval sum of f over [n,n+k). Summing f over all m gives O(X/Y) by prime-power counting: powers above 3X contribute zero, all other powers have O(X/p^j) multiples, and Chebyshev summation gives Σ_(p>Y) Σ_(j≥2) log p/p^j ≪1/Y.

For any bad start for the large-prime part choose one witnessing interval whose mean of f exceeds η/2. Greedily choose the earliest remaining start, take its interval and remove all remaining starts that lie in it. The chosen intervals are disjoint, and each removes at most its length in starts. Their total length is at most (2/η) times their combined f mass, hence O_η(X/Y). This proves the one-sided weak maximal bound for this concrete problem, without a log factor or a claim of disjoint prime support.

## Optimize against the small-prime factorial term

For primes at most Y, the same truncated factorial-moment argument applies on each dyadic width band. For any threshold Y of fixed polynomial order in X, its sum across bands is O_(β,η,r)(X/K^r+Y^r log X): the inverse powers of the width form a geometric series and the finite-window CRT error contributes O(Y^r) per active band. Thus the full count is O(X/K^r+X/Y+Y^r log X). Set Y=(X/log X)^(1/(r+1)) to balance the latter terms and obtain the theorem.

The disjoint intervals control one fixed large-prime mark measure across all widths. At the single-square scale this improvement does not say large squares disappear; the claim requires loss of a fixed multiple of the width.
