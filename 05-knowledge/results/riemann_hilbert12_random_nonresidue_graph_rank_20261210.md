# Prime nonresidue graphs give the full distribution of the hidden rank

For an ordered tuple of distinct primes p₁,…,p_r≡1 mod 4, let K=Q(√p₁,…,√p_r). By the [fixed-base rank formula](https://github.com/eliottcassidy2000/math/commit/f5a738670792012d2a4f39fceb97942c7088a6e7), the optimal rank of a central elementary quadratic extension avoiding cyclotomic overlap is

    binom(r,2) − r + c(Γ),

where Γ has an edge ij precisely when (p_i/p_j)=−1 and c counts its components. The same rank is [attainable with no new finite ramification](https://github.com/eliottcassidy2000/math/commit/8ba6586e575ff5ae45d7c6f56f2e87bea80a31be).

Sample the tuple uniformly with all p_i≤X. Then Γ has the uniform random-graph law to relative error o(1), *uniformly over all individual labeled graphs*, for fixed r and also for r=o(√log X). In particular, as r tends to infinity in that range, the typical rank is the smallest possible value binom(r−1,2), with probability 1−o(1). Full saturation is rare: its probability is (1+o(1))·2^(-binom(r,2)). This holds with simultaneous prime cutoffs, not just iterated limits in which each new prime is taken larger than all earlier choices.

## Uniform cancellation of every nonempty edge product

Let P=# {p≤X:p≡1 mod 4}; the fixed-modulus prime number theorem gives P comparable to X/log X. For a nonempty set S of edges, choose one edge ij in S and freeze all other primes. Quadratic reciprocity makes the symbol on each edge symmetric since all primes are 1 mod 4. The product on S, summed over admissible p_i,p_j, is, up to a fixed scalar of absolute value at most one,

    Σ_(u,v≤X) a_u b_v (u/v),

where a_u and b_v are supported on primes 1 mod 4 and have absolute values at most one. All other edges involving i or j contribute separate weights on the corresponding endpoint; weights also exclude coincidences with any frozen prime. The condition u≠v adds no correction, since the quadratic symbol is zero on that diagonal.

Apply the [Heath–Brown quadratic large sieve, Theorem 1](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/72/3/108575/a-mean-value-estimate-for-real-character-sums) and Cauchy–Schwarz. The two weights have squared norms at most P, and the large-sieve constant for odd squarefree u,v≤X is O_ε(X^(1+ε)). This bounds the bilinear sum by O_ε(P X^(1/2+ε)). Summing over the frozen variables and dividing by (P)_r, the number of ordered distinct tuples, gives

    |E ∏_(ij∈S) (p_i/p_j)| ≪_ε X^(−1/2+ε)

after absorbing logarithms. The constants are uniform over S and r in the claimed range, since P^(r)/(P)_r stays bounded there.

Expand the indicator of any prescribed pattern of signs. Writing e=binom(r,2), its probability is 2^(−e) times 1+O_ε(2^e X^(−1/2+ε)). This gives the uniform relative error, since 2^e=X^o(1) in the stated range. In fact the same proof works up to r≤(1−δ)√(log X/log 2) for any fixed δ>0, choosing ε sufficiently small.

## Consequences for the rank law

The number of connected components in the limiting model is that of G(r,1/2), so the probability of any rank value is the fraction of labeled graphs with the matching component count, up to the same relative error when that fraction is nonzero. Full rank requires the graph with no edges. Minimum rank requires a connected graph. In the growing-r regime, disconnection has probability tending to zero: union-bound over a component set of size j≤r/2, with no edges across its cut, using Σ_j binom(r,j)2^(−j(r−j)). Thus the maximum rank achieved by deliberately chosen splitting primes is not the usual rank of a randomly sampled base, even though the usual rank remains quadratic in r.

These statements use the particular class of central elementary quadratic extensions in the fixed-base formula; they do not claim a random model for all number fields or for Λ-scheme periodic points.
