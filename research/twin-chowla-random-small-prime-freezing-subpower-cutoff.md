# The random Chowla energy tolerates freezing every prime up to X^(1/log log X)

[Shannon's frozen-parity model](https://github.com/eliottcassidy2000/abstract-structures/blob/3f493b3130ee9af402f2f6287a5a94317620eadb/abstract-concepts/chowla-random-pell-uniform-frozen-parity-budget.md) pays 2^d for d chosen calibration bits. Here the prime parities need not be arbitrary directions: for **small primes** one can replace that cost by the number of smooth squareclasses actually represented. This lets us freeze far more than logarithmically many signs and still reach the logarithmic energy thresholds of the conditional twin-prime test.

**Theorem (random model).** Fix 0<θ<1 and put Q=X^θ, z=X^(1/log log X) for large X. Independently randomize the signs at primes greater than z. Freeze all primes at most z, and, if desired, also all primes dividing the marked modulus q<=Q. These extra signs and the small-prime signs can be chosen adversarially **after** the random draw, even separately for every q, named root and endpoint. For the pooled or named-root prefix energies of f(n)=f_prime(n) f_prime(n+2) on odd n in (X,2X], the expected contribution of good starts is at most X^(1+θ+η+o(1)) for any fixed η>0. The remaining starts contribute O_A(X²/(log X)^A) for every fixed A, deterministically and uniformly in every assignment. In particular choose 0<η<1−θ: with probability 1−X^(−c_θ+o(1)), and almost surely along dyadic X under a common coupling, both total energies are o(X²/(log X)^A) simultaneously for every fixed A. This is not a conclusion about the fully fixed Liouville function.

## The exceptional starts have negligible energy

Write P(n)=n(n+2), L=log X, and let s(n) be the product of primes at most z with odd valuation in P(n). Call a start bad if s(n)>X^η. It then has a squarefree odd divisor d of s(n) with X^η<d≤zX^η: multiply the small primes one at a time up to the first threshold crossing. Fix η<1 so d<X for large X. The count of n with d|P(n) is O(X·2^ω(d)/d). With δ=(log log L)/log z, Rankin's inequality gives

    #bad ≪ X · X^(−ηδ) ∏_(p≤z)(1+2p^(−1+δ)).

The log of this Euler product is O(log L). Indeed from π(u)≪u/log u and partial summation,
    
    Σ_(p≤z) p^(−1+δ) ≪ log log z + exp(δ log z)/(δ log z)
                       ≪ log L,

where the integral after y=δ log u is ∫e^y/y dy; here exp(δ log z)=log L. Meanwhile δL=(log L)(log log L). Thus #bad ≪_A X/L^A for every fixed A.

A trivial count bounds the pooled bad energy at one prefix by

    ≪ X Σ_(bad n) Σ_(q≤Q,q odd,q|P(n)) 2^ω(q)
    ≪ X Σ_(bad n) τ(P(n))².

For the first step the whole pooled occupancy is O((X/q+1)2^ω(q)), and the squared bad count is at most this occupancy times the bad count. The named-root version costs no factor 2^ω(q) and is also bounded by the same expression. Use Cauchy–Schwarz, τ(P(n))≤τ(n)τ(n+2), and fixed divisor moments to make this O_A(X²/L^A). This bounds even an adversarial contribution with no live prime at all.

## Conditional orthogonality after grouping by the real frozen record

For a good site, the small-prime squareclass tag s(n) has at most X^η possible values. For a fixed modulus q, adding primes dividing q to the frozen record costs at most 2^ω(q)=X^o(1), independently of their sizes. Inside any one full frozen tag, the remaining prime parity characters for distinct starts are orthogonal on a common octave: otherwise their *full* squareclasses would agree, contradicting the [Pell squareclass separation](https://github.com/eliottcassidy2000/abstract-structures/blob/91cd60e9e4880ab890e471ec6a12776ca5c38134/abstract-concepts/pell-squareclass-separation-and-random-named-root-chowla.md) for (n+1)²−P(n)=1. This uses only injectivity of full squareclasses, not joint independence of four or more rows.

On any prefix, split its sum into Z_s indexed by these full tags. For every assignment of the frozen signs,

    |Σ_s (frozen character at s) Z_s|² ≤ X^(η+o(1)) Σ_s |Z_s|².

The right side has expectation at most X^(η+o(1)) times the site occupancy by within-tag orthogonality. The inequality is pointwise in the live signs, so it controls an adversarial supremum before averaging, not a union bound over possible assignments. Summing with weights q and integrating in t gives the expectation bound from Σ q·occupancy≪XQ log X. The bad part is uniform deterministic; combine by |a+b|²≤2|a|²+2|b|². Markov with fixed power slack gives a failure probability X^(−c_θ+o(1)) and Borel–Cantelli applies along dyadic X. The same infinite random prime signs can be used at all scales, taking just the live coordinates for each cutoff.

## Archive routes

- [Two Gram rows at one fixed prime](https://github.com/eliottcassidy2000/math/blob/b3c0c86fda36deb1d574fafc4e3c4f1091afd2cd/research/two-gram-rows-fixed-prime-square-root-obstruction.md) distinguishes a sign valid at one depth from a calibrated uniform estimate. Here the supremum over assignments happens before taking expectation.
- [The Schur gap-rule obstruction](https://github.com/eliottcassidy2000/math/blob/b3c0c86fda36deb1d574fafc4e3c4f1091afd2cd/research/erdos592-schur-gap-rule-and-finite-state-barrier.md) keeps named finite masks rather than only their dimensions. Here tag occupancy, not the dimension of a frozen prime set, is what pays for the read.
- [Nine-vertex gain-two cube](https://github.com/eliottcassidy2000/math/blob/b3c0c86fda36deb1d574fafc4e3c4f1091afd2cd/05-knowledge/results/nine_wedge_cube_e61_20261129/CUBE.md) separates pairwise switch tests from higher-order coherence. The random energy here needs only the second moment, which survives even though four-site independence fails.

The gap to deterministic Liouville is explicit: the large-prime parity coordinates are still randomized. Freezing all of them is not justified by these estimates.

If independent adversarial assignments are allowed between distinct roots even in the pooled variant, use |sum_r Y_r|²≤R(q) sum_r |Y_r|² before integrating. This adds at most X^o(1) to the diagonal expectation (indeed Σ_(q≤Q) R(q)²≪Q log³ Q), so the exponent is unchanged. The same proof also permits a general cutoff with log z=o(L log log L/log L), strictly larger than the displayed example: then δL≫log L while the Euler product is still exp(O(log L)), so bad occupancy saves every fixed logarithmic power. One can assume log z≥sqrt L by allowing extra frozen signs, so δ stays small.
