# A203069 loses independently editable bits even under a growing small-prime sieve

Use Ramanujan's [prime-test transcript and local missing-sum computation](https://github.com/eliottcassidy2000/math/blob/847a7d68f4891368e42f3d7f8a8a7eea814aca96/05-knowledge/results/ramanujan_a203069_prime_query_blind_spot_20261213.md). An abstract feed gives a Boolean blocker value for each odd sum, true meaning rejected by the greedy sequence. Use the actual prime feed as the reference. We vary abstract answers, not actual primality.

**Exact fiber.** The permutation fixes each queried bit and leaves each unqueried bit entirely arbitrary. Necessity follows by reading the rejected candidates before each accepted minimum. Sufficiency follows by induction: retaining every tested outcome reproduces the same query path. Thus for any coordinate set J where changes are allowed, the family is an independent Boolean cube on the intersection of J with the never-queried sums. This includes infinitely many flips in one feed.

**Fixed wheel.** Allow changes only at odd sums coprime to M. Let B_M(Y) count these free bits for sums at most Y. Then
`B_M(Y) = #{p≤Y−6 : p odd prime, gcd(p+6,M)=1} + O(Y/log² Y),`
uniformly in M. Indeed an isolated prime blocker p gives exactly one missing sum p+6 by the local replay. Cluster consecutive odd primes at distance at most 128; every prime in a nonsingleton cluster belongs to a prime pair at one of these finitely many gaps. The affected interval in such a cluster is O(1) per prime by the bounded gaps and the width-eight reset. Thus the symmetric difference between the missing-sum set and the shifted primes has size O(Y/log² Y) by the [fixed-pattern upper-bound sieve, estimate (1.8)](https://www.numdam.org/item/10.5802/jtnb.538.pdf#page=5). Intersecting with any chosen wheel does not increase the error.

For fixed M, the prime number theorem in progressions gives
`B_M(Y) ~ Li(Y) · product_{q|M, q prime, q>3} (q−2)/(q−1).`
Among reduced residues modulo q only −6 is newly forbidden, unless q divides 6, when it is already excluded. Prime divisors of M and the initial odd boundary cause only finitely many exceptions. There are exactly 2^B_M(Y) distinct permitted prefixes extendable to feeds with the same full permutation.

**One infinite growing rule.** At sum s allow a flip only if s has no prime divisor at most log log s (fix all small s). Then the number B(Y) of free coordinates at most Y satisfies
`B(Y) ~ 4 e^(−γ) C₂ · Y/(log Y · log log log Y),`
where C₂ is the twin-prime product over primes q>2 of 1−1/(q−1)². For z=log log Y or log log Y−log 2, Chebyshev's bound puts the primorial M_z below a fixed power of log Y. The [Siegel–Walfisz estimate as stated by Chapman and Chow](https://wrap.warwick.ac.uk/id/eprint/195534/1/arithmetic-ramsey-theory-over-the-primes.pdf#page=6) summed over these residue classes has negligible error, as do the cluster remainder and prime divisors of M_z. Mertens's third theorem and (q−2)/(q−1)=(1−1/q)(1−1/(q−1)²) give the product asymptotic 4e^(−γ)C₂/log z: removing 2 and 3 from the Mertens factor multiplies it by three and removing 3 from the twin-prime product multiplies it by 4/3. For sqrt(Y)≤s≤Y the allowed coordinates are sandwiched between those two wheels, both with the same main term. The earlier interval has at most sqrt(Y) coordinates. This proves the asymptotic for the single growing rule.

In particular infinitely many independent bits can vary while every fixed prime eventually divides none of the altered coordinates. The twin-prime constant comes from an Euler-product identity applied to all unseen sums, not an infinitude result for actual missed prime sums or simultaneous prime pairs.
