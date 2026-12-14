# Transfer the composite Type II rare-miss law without the full CRT modulus

For the [conditioned composite row bank](https://github.com/eliottcassidy2000/each-problem/blob/fda18c78d3fec76ea09bb97f8151da87388fd40e/erdos-242/type-ii-composite-cofactor-conditioned-miss-law.md) at any fixed numerator m>=4, let B be the fixed small cofactor register, let Q_K be the large prime coordinates q of rows Y<=K, and write a_q(b) for the hit proportion among units modulo q once the unit phase b modulo B is fixed. Omit finitely many small q so that a_q(b)<=1/2 as in that construction. Its result gives, uniformly in b,
```
lambda_b = sum_q a_q(b) = O_m(log²(2K)),
M_b = product_q (1-a_q(b)) >= exp(-2 lambda_b),
a_q(b) = O_(m,epsilon)(q^(-1+epsilon)).
```

**Theorem.** There is c_m>0 such that for K tending to infinity with K<=exp(c_m (log X)^(1/6)), the actual prime miss probability on (X,2X], conditional on phase b, is (1+o(1))M_b uniformly in b. This works for the full specified bank or any subbank of its lanes, so it preserves the relative improvement over the prime-only bank. The earlier direct transfer required K=O_m(log log X). This is not the miss law for all Type II rows or a solution of Erdős–Straus.

## Why only intersection moduli of depth log² K are needed

Choose consecutive even and odd Bonferroni truncation orders near R=C_m log²(2K), with C_m sufficiently large. In the independent model the grade-R error is at most lambda_b^R/R!; this is also an upper bound times two in any measure with density at most two relative to the model. Choose C_m large enough that it is o(M_b), using the displayed lower bound and Stirling's inequality.

An intersection of at most R+1 row hits in a named phase is a union of reduced CRT classes modulo B times the product of those q's. Across all terms the number of classes and the largest such modulus are each exp(O_m(log³(2K))): there are O_m(K) coordinates, at most mK classes per coordinate, and at most O_m(log² K) coordinates in a term. We do **not** use prime equidistribution modulo the common modulus for the entire bank.

## Keep the possible exceptional character as a temporary tilt

Use the classical [prime number theorem with exceptional term](https://ndl.ethernet.edu.et/bitstream/123456789/23715/1/Hugh%20L.%20Montgomery.pdf#page=397) and [Landau–Page uniqueness](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B49458BB98CB2D9C93ACF3BB09B4B08D/S0010437X16007296a.pdf/dense_clusters_of_primes_in_subsets.pdf#page=11). On (X,2X] and moduli up to exp(c sqrt(log X)), for a sufficiently small absolute c, the normalization by the ordinary logarithmic integral gives a uniform per-class error O(exp(-c' sqrt(log X))). The main term is the uniform reduced-class mass, corrected by -gamma chi(a) times that mass when the modulus is divisible by the possible single exceptional conductor f. Here 0<=gamma<=1 is the ratio of the integrals with integrands t^(beta-1)/log t and 1/log t on the interval; beta is the real zero. If there is no such conductor in an intersection modulus all terms are ordinary. With c_m small enough, both the modulus bound and the sum of the per-class errors, even across all Bonferroni terms, leave total error O(exp(-c'' sqrt(log X)))=o(M_b).

If f divides the full CRT modulus, define a bona-fide probability tilt on its units by 1-gamma chi; otherwise use the uniform model. The marginal on any intersection modulus is exactly its prime main term, since any marginal that does not contain the conductor averages chi to zero. For large X a possible exceptional conductor does not divide B: no fixed primitive character has a real zero approaching one as X grows. Hence conditioning on the phase b has equal total mass in both models. Apply the two Bonferroni bounds with these tilted marginals. Their truncation errors are o(M_b) because the tilted measure is at most twice uniform, so the prime miss probability matches the tilted miss to additive o(M_b).

Finally, if the tilt occurs, choose the largest prime q_* outside B dividing f. It is a bank coordinate and tends to infinity whenever this case persists: the conductor tends to infinity and the bank modulus is squarefree outside fixed B. After freezing every other coordinate, the character still has zero average on units modulo q_* (its local factor there is nonprincipal). On the **miss** subset at q_*, the absolute integral of that character is therefore at most a_q*(b), simply by integrating instead on the omitted hit subset. Consequently the relative difference between the tilted and uniform miss products is at most a_q*(b)/(1-a_q*(b))=o(1). This keeps the original law without deleting a row or assuming the exceptional zero away. Averaging the finitely many b gives the unconditional claim, and applying it to the prime-only subbank gives the same relative improvement ratio.

The reusable distinction is between the common CRT modulus of a whole event and the moduli of its short moment tests. The exceptional twist shares one actual prime coordinate with the event; integrating over that coordinate charges only the probability of a hit there, not the rare miss probability of the full board.
