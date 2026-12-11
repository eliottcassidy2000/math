# A wider prime bank shortens the Erdős #930 random-start threshold

The [short-start comparison](https://github.com/eliottcassidy2000/math/commit/fd3960c7800d5ea4d3b145c65253ec64336997c4) can use every prime W<p<=P(W), still marking only valuation exactly one. Put lambda=sum (p−1)/p². Choose the start uniformly in any interval of X nonnegative consecutive integers and suppose log X/(log P log W) tends to infinity.

**Lattice threshold.** If ell is an integer of order at most (log W)^2, W exp(−lambda ell)->tau in (0,infinity), and exp(−lambda)->q<1, then the largest unmarked gap L satisfies

    Pr(L < ell) -> exp(−(1−q)tau).

For r disjoint test gaps and their possible predecessors, the number of queried sites times lambda is O_r(log W). Bonferroni truncated at D_r log W primes has CRT truncation error O_r(W^(−r−2)), taking D_r sufficiently large. There are at most P^j prime choices at order j, with moduli at most P^(2j), so replacing the CRT probabilities by short-start probabilities adds error <=X^(−1) exp(O_r(log P log W)), negligible by hypothesis. Avoiding u queried sites has CRT probability exp(−lambda u)(1+o(1)) because u² sum_{p>W}p^(−2)=o(1). Inclusion-exclusion requiring the r predecessors to be marked supplies (1−exp(−lambda))^r; this stays bounded away from zero. Tuples with interfering predecessors are impossible; all other ordered r-tuples number W^r(1+o(1)). The factorial moments of the marked-predecessor gap count tend to ((1−q)tau)^r. The initial boundary run is negligible, proving the claim by the Poisson limit.

The same first and second moments prove concentration above and below the threshold when W exp(−lambda ell) respectively vanishes or diverges at a power rate. At those thresholds lambda ell remains O(log W), so the Bonferroni argument still applies.

**Three scales.**

1. P=W^theta for fixed theta>1: the classical reciprocal-prime estimate gives lambda->log theta, hence L~log W/log theta in probability. That improves the narrower bank's (log W)^2 at the same condition log X/(log W)^2->infinity. Because theta is fixed, center along lattice subsequences rather than asserting a continuous Gumbel limit.
2. log X=(log W)^A, A>2: take log P=(log W)^(A−1)/log log W. Then L~log W/((A−2)log log W) in probability.
3. At fixed positive integer b, take log P=exp(c/b)W^(1/b)log W. Then lambda=(log W+c)/b+o(1), and L is b−1 or b with probability tending to one. The exact limiting probability of b−1 is exp(−exp(−c)); the two remaining tails vanish by the first and second moments at b+1 and b−1. For b=1 the lower tail is absent.

A qualifying prime cannot divide two sites because it exceeds W. The same bank therefore certifies every selection of disjoint intervals containing a run longer than L. This does not give the deterministic perfect-power exclusion for all starts.
