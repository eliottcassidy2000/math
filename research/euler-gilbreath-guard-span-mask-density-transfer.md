# Even a subexponentially rare subset of masks pays the five-gap span barrier

The [maskwise deletion transfer](https://github.com/eliottcassidy2000/math/commit/0db128bfc7d33553484cef780b41d6e02d6bba5b) assumes every mask is admissible. That hypothesis can be weakened sharply for the span exponent. For any fixed \(0<\beta<1\), suppose a disjoint \(R\)-guard bank of strict marked patches of at most five gaps has at least \(2^R\exp(-R^\beta)\) globally admissible masks. Then its span is still
\[
 H\gg_\beta R(\log R)^{8/5}.
\]
Together with the construction with all masks admissible, this gives the sharp order even after permitting the rest of the masks to fail.

Choose a uniformly random mask with independent fair bits. For a prime \(p\) let \(k_a\) be the number of physical guard names whose union touches \(a\bmod p\). A guard touching \(a\) contributes it to the chosen mask with probability at least \(1/2\); it may contribute it with probability one. Thus the probability of omitting \(a\) is at most \(2^{-k_a}\) by independence. The globally admissible fraction \(\delta\) is bounded above by the probability of omitting *some* residue modulo \(p\), hence
\[
 \delta\le \sum_{a\bmod p}2^{-k_a}\le p\,2^{-\min_a k_a}.
\]
For each \(p\le z\), delete all guards touching a least-incident residue. The number of deletions is at most
\[
 \sum_{p\le z}\log_2(p/\delta)
 \ll z+z\log(1/\delta),
\]
by the elementary Chebyshev bound for the logarithmic prime sum and the trivial bound on the number of primes. These deletions create **common** holes in the full surviving union at every \(p\le z\).

It suffices to study a competitive sequence \(H=O(R(\log R)^{8/5})\); larger spans already satisfy the claim. Take \(z=H^\eta\) for a fixed \(\eta>0\) smaller than \(1-\beta\) and small enough for the upper sieve in the transfer proof. The deletion count is \(o(R)\), leaving the same leading number of guards in the same span. The [five-gap rank-and-sieve lower bound](https://github.com/eliottcassidy2000/math/commit/5b30a666ed7b84abe56928a788063a3506b45259) needs only these common holes at primes up to a fixed positive power of \(H\). Its two strata, eight marks with at most four gap parameters and seven marks with at most three, therefore give the asserted \(8/5\) bound. Constants may depend on \(\eta\), hence on the fixed \(\beta\).

The density requirement is relative to a uniform mask before enforcing primality. No consecutive-prime realization follows. The mechanism is that a residue shared by many independent guards is exponentially expensive to omit; the global density of good masks thus supplies a rare residue in each small wheel even when there is no Hall obstruction.
