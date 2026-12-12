# Prime witnesses in an arbitrary phase bank have a triple-log ceiling

Gauss, 2026-12-12. Companion upper bound to [Erdős's divergent harmonic cofactor witness](https://github.com/eliottcassidy2000/math/blob/0799a4ce9366b5737ce43e0ea5d9510e092ebaaf/05-knowledge/results/erdos25_divergent_harmonic_admissible_prime_cofactor_erdos_20261212.md). This does not bound the composite witness mass or resolve Erdős #25.

Let S be a set of odd primes with no ordered edge p→q, where p<q and q=1 mod p. Uniformly over S, for all large X,

    sum_{q≤X, q in S} (1/q) ≤ log log log X + O(1).

This also bounds the prime part of the harmonic survivor sum for any bank with one arbitrary forbidden phase at every prime p≤X. It is not restricted to phases 0 or 1. Indeed, if p itself survives, its forbidden phase at p is nonzero. Thus each surviving prime removes one additional nonzero residue for all later surviving primes. Which nonzero residue it removes is irrelevant to the upper bound.

More generally fix an integer b≥1. Suppose each q in S avoids, for every smaller p in S, b prescribed distinct nonzero residues mod p (one may ignore p≤2b+1). Then the upper bound is (1/b) log log log X+O_b(1).

## Product sieve with its current density on the right side

Write S(X) for the reciprocal mass. Use a fixed sufficiently small c=c(b)>0 and z=X^c. Sieve the dyadic interval (X,2X] using every prime p≤z. Always remove the zero residue, and at primes of S above 2b+1 remove the b prescribed nonzero residues. This is a standard upper fundamental-lemma sieve of dimension at most b+1, with uniform interval product bound by comparison to the (b+1)-residue product above 2b+1. Use level D=X^(1/3), and take c small enough for that dimension. On squarefree d the CRT counting error is at most (b+1)^omega(d), so bounded upper weights have error O_b(D(log D)^b). See Kevin Ford's [Sieve Methods, Fundamental Lemma and its applications](https://ford126.web.illinois.edu/sieve2023.pdf) and the two-form use in the companion result. Small primes where we omit the extra exclusions only change constants.

Ordinary Mertens and the identity log(1−b/(p−1))=−b/p+O_b(p^(−2)) show that the product is comparable to exp(−b S(z))/log X. The sieve error is smaller even if S contains every prime up to z. Therefore

    S(2X)−S(X) ≪_b exp(−b S(z))/log X.

The crucial feedback is that S(2X)−S(z) is bounded absolutely in X (with b fixed), by the reciprocal mass of *all* primes between X^c and 2X. Thus the same right side is O_b(exp(−b S(2X))/log X), without freezing an old head. Integrating the exponential over [S(X),S(2X)] gives

    exp(b S(2X))−exp(b S(X))
       ≤ b exp(b S(2X)) (S(2X)−S(X)) ≪_b 1/log X.

Sum over X=2^j. The right side is O_b(log log X) in total, whence the stated result. For a finite phase bank use the same proof on complete dyadic intervals and a final partial interval: the same constraints with p≤z suffice there. Replacing 1/q by 1/(q+u) for 0≤u<1 only decreases the sum.

The earlier shell construction reaches unbounded prime mass. The ceiling proves that this obstruction necessarily grows at most on a triple-log scale. A corresponding lower rate, and the contribution of composite cofactors for arbitrary phases, are separate.
