# A GRH log-squared ceiling for periodic signed prime tapes

The [raw bounded-gap wheel ceilings](https://github.com/eliottcassidy2000/math/blob/1825367966e3a21b8a658934d7d5b22f6d049ea6/research/littlewood-gilbreath-raw-small-gap-sharp-wheel-runs.md) do not extend automatically to positive-depth folds. There is a different sieve for a **periodic ordinary signed** difference record, which needs no upper bound on the raw gaps.

**Claim.** Fix r≥1. In a block of N consecutive primes in [X,2X], suppose the r-th *ordinary signed* differences have period L on their defined range. Under GRH for the relevant number fields, N=O_r(L log²(2X)), uniformly in the tape, its mean, and L. Thus an arithmetic run of gaps (constant signed second difference) has O(log² X) prime positions. The same ceiling holds for period-L signed gap increments with zero or nonzero drift. The proof works even for a list of increasing primes not assumed consecutive.

## Polynomial phase lemma

Let f be any nonconstant rational polynomial of degree at most r that takes values in [X,2X] and is prime at each integer t in an initial interval 0≤t<M. Then, conditionally, M=O_r(log²(2X)). It suffices to consider M>r. Interpolation on 0,…,r in the Newton binomial basis shows that g=r!f has integer coefficients and coefficient heights O_r(X). Put d=deg g, and A=lc(g)≠0. The polynomial A^(d−1)g(T/A) is monic integral; its roots, which are A times the roots of g, have size O_r(X) by the Cauchy root bound before scaling.

Take its splitting field and adjoin sqrt(R), where R is the positive squarefree radical of 2r!|A|. This auxiliary quadratic field is important: it makes every prime dividing 2r!A ramify, so an unramified split prime does not divide the clearing denominator or leading coefficient. The resulting field E has degree at most 2r! and log |disc(E)|=O_r(log(2X)). One elementary justification for the latter is to choose a bounded integral linear combination of the generating roots and sqrt(R) which separates all embeddings: avoid finitely many proper hyperplanes in an integer grid with side length greater than the number of pairs of embeddings. Its conjugates are O_r(X), and the field discriminant divides the discriminant of that integral primitive element's minimal polynomial. Repeated polynomial roots cause no problem because one uses distinct field embeddings, not the discriminant of g itself.

Apply [Bach–Sorenson's effective Chebotarev bound under ERH](https://doi.org/10.1090/S0025-5718-96-00763-6) to the identity conjugacy class. There is a completely split, unramified prime q=O_r(log²(2X)). A root of the monic polynomial reduces to F_q, so after dividing by A we get an index class t modulo q with g(t)≡0; q∤r! makes q divide f(t). For all sufficiently large X this q is smaller than X. Hence any interval of q consecutive indices is impossible. The finitely many smaller X can be absorbed for increasing prime lists (or for nonconstant polynomial lists by the bounded multiplicity of each value).

For quadratics there is a simpler certificate: use the discriminant of f, with square discriminant or zero requiring no discriminant extension, and the auxiliary square root of the bad-prime radical. Only a biquadratic field is needed. For example the actual run starting at 128981 and ending at 129037 is f(t)=128981+t(t+1), t=0,…,7. Its first root modulo a prime occurs modulo 23, at t=8 or 14. At the next prescribed index t=8 the formula gives 129053=23·5611. A sieve through 10⁷ found eight prime positions as the record for each of the positive and negative constant signed second-difference runs; the conditional theorem does not rely on a census.

## Applying the lemma to an arbitrary fixed order and period

Let T denote forward shift and Δ=T−1. The identity
```
(T^L−1)^r = (1+T+…+T^(L−1))^r Δ^r
```
shows that on each phase i modulo L the r-th difference in the lap index is constant as long as it is defined. Every argument stays within the original block. Each phase is therefore a polynomial of degree at most r by discrete summation. If a longest phase has at most r entries the bound is immediate; otherwise that polynomial is nonconstant since prime values strictly increase. Its length is O_r(log²(2X)) by the lemma. Summing over phases proves the claim. This argument extracts a **marked modular root on a named phase**, in contrast to density-only veto counting.

## Transfer limits

A constant or periodic unsigned Gilbreath row need not give such a signed polynomial phase. Absolute-value gates can change the signs. Periodicity of congruence classes is also insufficient: [Shiu's theorem](https://academic.oup.com/jlms/article-abstract/61/2/359/870705) gives arbitrarily long congruent consecutive-prime strings and hence long divisibility runs in difference rows without any exact polynomial identity. The result gives a GRH route for the signed periodic branch but not the full conjecture, raw Cramér gap bound, or arbitrary parity/odd-prime divisibility runs.
