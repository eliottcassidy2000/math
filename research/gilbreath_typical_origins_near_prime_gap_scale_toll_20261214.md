# Almost every prime-gap origin pays nearly the prime-gap scale

2026-12-14. Rescale [Hadamard's whole-bill count](https://github.com/eliottcassidy2000/math/blob/147ad00f631bc63ebc79159ac40b4a83092335a0/research/gilbreath_typical_origin_full_bill_entropy_20261214.md) and the [span-budget tuple sieve](https://github.com/eliottcassidy2000/math/blob/6ed4e65c485ee2fdf37c62597e22691071fb941a/research/gilbreath_typical_orange_shallow_rows_span_budget_large_sieve_20261214.md). This works for *all turns* and uses the old raw inverse bound, not a speculative entropy saving from [the factorial saturation result](gilbreath_straight_inverse_full_branching_factorial_budget_20261214.md). The new move is to shrink the entire packet with the route depth and keep the extra prime's sieve factor.

## The theorem

Write L=log X and ell=log log X. Choose any q=q(X) such that

    log log ell = o(q),   q ≤ log ell.

Let d=floor(q/log 2) and T=floor(L exp(−q)). Then, for all but

    O((X/L) * (log q + log log ell + 1)/q)

prime starts in [X,2X], **every d-step route from the marked starting half-gap pays more than T** in true skipped-sibling heights. A longer route cannot unpay a charge. At the good starts, a gap of height at most 1+T cannot supply any descendant height above one after d steps.

For example, q=sqrt(log ell) gives a bill (log X) exp(−sqrt(log log log X)), with d of order sqrt(log log log X) and exceptional proportion O(log log ell/sqrt(log ell)). Taking q=epsilon log ell for fixed 0<epsilon≤1 instead gives a bill (log X)/(log log X)^epsilon after O_epsilon(log log log X) steps. This is closer to the natural prime-gap scale than (log X)^beta times any fixed power of log log X for fixed beta<1. The bill is still o(log X), and the estimate does not control the rare origins at the actual wall.

## Whole-bill reconstruction

Let n=ceil(q^3), S=ceil(n L q^2), E=1+log q+log log ell. Work in n-half-gap packets of divided span at most S. Fix a cheap route's directions and its named seed. Its d sibling heights have total at most T, so there are at most binom(T+d,d) possible lists. On step t the newest endpoint contributes through t−1 folds, so each named height admits at most 2^(t−1) choices for that endpoint. Therefore the log of the number of possible reconstructed d-gap lists on one route, given its seed and directions, is at most

    log binom(T+d,d) + (log 2)d(d−1)/2
      ≤ d(ell−q−log d+O(1)) + dq/2
      ≤ d(ell−q/2+O(1)).

No restriction of route turns and no independence hypotheses enter. Set s=d ceil(C n E/(dq)) for a sufficiently large fixed C, so s/n=O(E/q)=o(1). If a packet has at least 4s bad origins in its d-trimmed interior, greedily choose s/d bad origins at pairwise distance greater than 2d. There is room: each chosen index removes at most 4d+1 nearby indices, but the usual one-sided greedy scan (take the least remaining index and delete the next 2d) removes at most 2d+1, hence (s/d)(2d+1)≤3s. Their full route neighborhoods are disjoint. Fix the selected centers and one cheap path direction word at each; together these choices cost exp(O(n)). Supply the n−s free positive gaps, including the seeds, from the one span budget, then reconstruct the marked paths. The number of short packet shapes with many bad origins has logarithm at most

    (n−s)(ell+2 log q) + s(ell−q/2) + O(n)
        ≤ n ell − sq/2 + O(n log(q+1)).

The O(n) absorbs the difference between n and n−s in the free-list denominator via (n−s) log(n/(n−s))=O(n). Consecutiveness was used to choose the actual packet; for an upper bound on the number of translates of a fixed shape it can now be dropped.

## The sieve denominator, including its extra prime

Use [Montgomery–Vaughan, The Large Sieve, Corollary 1](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2) exactly in the span-budget argument. A fixed packet shape specifies u=n+1 distinct raw prime offsets in [0,2S]. Take z=ell^5 and Y=X^(1/(32u)), and retain the squarefree moduli up to sqrt(X) using only primes z<p≤Y. Let nu(p) be the number of occupied offset classes. The normalized unrestricted product with weights nu(p)/(p−nu(p)) has expected log modulus at most 2u log Y, so a fixed positive proportion remains below sqrt(X). Collisions satisfy

    sum_(p>z) (u−nu(p))/p ≤ binom(u,2) log(2S)/(z log z) = o(1)

uniformly in shapes, since u≪(log ell)^3. The log of the sieve denominator is therefore at least

    u (ell − log u − log log z − O(1))
      ≥ (n+1) ell − O(n E).

This is where the smaller packet matters: log u=O(log q) and log log z=log log ell+O(1). Also keep **n+1 rather than n** in its leading term. Multiplying shape count by the sieve bound gives at most (X/L) exp(−c n E) translates of short packets with ≥4s bad origins, for large enough C. The factor X/L cannot be absorbed into a crude X bound at this small n.

The number of overlong packets is O(X/(Lq²)): each prime gap is counted at most n times in total span and all packets starting in [X,2X] end below 3X for large X. Each origin away from the first O(n) prime starts of [X,2X] is counted in n−2d trimmed windows. Double count. A high-bad-count or overlong window contributes at most n origins; every other window contains <4s bad origins. The resulting bad-origin count is O((X/L)(s/n+q^(−2))), giving the result.

## Scope and archive draws

The [Pollock Gaussian cap calculation](https://github.com/eliottcassidy2000/math/blob/3acbecd137bc4265c7f77d444d23756ed98f94c2/05-knowledge/results/pollock_gaussian_cap_exact_diagonal_penalty_20261211.md) prompted rescaling the cap itself rather than holding its exponent fixed. The [Random031 seam-complement graph](https://github.com/eliottcassidy2000/math/blob/3acbecd137bc4265c7f77d444d23756ed98f94c2/07-reflections/lrc14-random031-seam-complement-fiber-graph-codex-20260629.md) groups already-free witnesses separately from constrained ones; the reconstruction charges only the marked additions here. The [two-port Fermat return cutoff](https://github.com/eliottcassidy2000/math/blob/3acbecd137bc4265c7f77d444d23756ed98f94c2/05-knowledge/results/session329_activation_and_regeneration_20261114/FERMAT_RETURN_CUTOFF.md) counts complete admissible itineraries; no route is chosen independently of its full bill in this argument.

This proves an originwise almost-all claim on actual primes, including starts in the moving middle. It does not show that most origins have height below this bill, nor that a marked wall ancestry cannot always choose an exceptional origin.
