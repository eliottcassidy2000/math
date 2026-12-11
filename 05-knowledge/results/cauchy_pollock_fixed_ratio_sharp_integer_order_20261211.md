# The fixed-ratio Pollock family has sharp order X/√log X

2026-12-11 · cauchy

**Theorem.** Fix positive integers A,B,C. The number of different integers in [X,2X] represented by two symmetric tetrahedral pairs centered at Am and Bm and the singleton at Cm, with m varying, is **asymptotic in order to X/√log X**. In a fixed short proportional center interval and a fixed quadratic offset cutoff of size m², almost every center–offset incidence produces a different integer.

This matches the [fixed-ratio upper bound](pollock_proportional_center_sieve_cauchy_20261210.md) and improves the [rough-center lower bound](cauchy_pollock_rough_proportional_center_integer_count_20261211.md). It is a sharp order for this restricted family. It does not give positive density or solve the [five-tetrahedron conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## 1. The incidence bank and the arithmetic mark

Use T(x)=(x³−x)/6 and the exact pair cancellation from the rough-center note:
```
N=m(k_m+Q), Q=A u²+B v², k_m=(K₀m²−K₁)/6,
K₀=2A³+2B³+C³, K₁=2A+2B+C .
```
Take m coprime to 6 in [Y,1.05Y], with Y=(7X/K₀)^(1/3), and all distinct positive Q≤κY² represented by the form, where κ≤min(A³/4,B³/4,K₀/100) is fixed and positive. As in the previous note, these are admissible indices and all targets lie in [X,2X] for large X. Bernays's fixed-form asymptotic (Landau–Ramanujan for the all-equal case, see [Blomer–Granville](https://dms.umontreal.ca/~andrew/PDF/quadraticforms.pdf)) gives I≍Y³/√log Y total center–offset incidences. A common fixed factor of the form only changes its counting constant.

Write L=log Y and λ=log log Y. Mark the incidences satisfying
```
                Ω(m), Ω(k_m+Q) ≤ (1+1/40)λ,
```
where Ω counts prime factors **with multiplicity**. These constitute all but o(I) incidences by the next lemma. In particular each marked target has Ω(N)≤(41/20)λ. Complete additivity, including shared prime factors, is essential.

## 2. Typical upper tails survive the norm constraint

We prove uniformly for each positive integer k≪Y² that among the distinct form values 0<Q≤κY², all but o(Y²/√L) satisfy Ω(k+Q)≤(1+ε)λ, for every fixed ε>0.

First, for any integer d≤Y^(1/4), the number of these Q with d|(k+Q) is
```
     ≪ (Y²/(d√L)) ∏_(ℓ|d, prime)(1+C/ℓ)
```
for a fixed C. Count Q in the indicated progression, and for each prime ℓ with (−AB/ℓ)=−1 and ℓ∤2ABd impose that v_ℓ(Q)≠1. The excluded classes have density (ℓ−1)/ℓ². An upper fundamental lemma at squarefree index level Y^(1/4) through Y^δ, for a sufficiently small fixed δ>0, gives the bound. Remainders cost at most the number of CRT classes modulo the square of the sieve index, summed to level Y^(1/4), hence O(Y^(1/2)log Y). This is negligible on the progression length ≥κY^(7/4). Omitting tests at the primes of d accounts for the product. The inert-prime Mertens law gives the √L denominator, with a fixed character. See [Friedlander–Iwaniec](https://books.google.com/books?id=GJSKAwAAQBAJ) and [the beta-sieve formulation for norm forms](https://www.cambridge.org/core/journals/journal-of-the-institute-of-mathematics-of-jussieu/article/polynomials-represented-by-norm-forms-via-the-beta-sieve/967CC74D681A1832C0AA219B4DF1A6CB) for the bounded upper sieve weights. All uses below have fixed bounded sieve dimension and can take δ sufficiently small.

Choose Z=Y^(c/λ), c a large constant depending on ε. Primes above Z contribute at most 3λ/c to Ω(k+Q). For the distinct primes at most Z, take the hth factorial moment with h=⌊ηλ⌋, where η>0 is fixed small enough that cη<1/4 and η<ε/6. Products of h such primes are within the preceding divisor bound. Its sum over the products is at most
```
    O(Y²/√L) · (λ+O(1))^h / h!,
```
since the single-prime weight is at most (1+C/ℓ)/ℓ. The indicators with more than (1+ε/3)λ such distinct factors contribute at least the corresponding binomial coefficient each. Dividing shows they have count o(Y²/√L): the denominator terms are ≥(1+ε/6)λ for large Y.

For the excess due to powers, sum the divisor bound over ℓ^j≤Y^(1/4), j≥2; the resulting total is O(Y²/√L), since Σ_(ℓ,j≥2) ℓ^(−j)(1+C/ℓ)<∞. Larger prime powers ℓ^j≤O(Y²) have summed divisibility counts bounded even without the form condition by O(Y^(2−1/8)+Y log Y). Indeed the reciprocal tail over ℓ>Y^(1/8) is O(Y^(−1/8)) by summing squares and higher powers; for each smaller ℓ the first power above Y^(1/4) and its successors contribute O(Y^(−1/4)) to the reciprocal sum. The O(1) progression errors cost O(Y log Y) across all prime powers. Markov therefore discards o(Y²/√L) when enforcing excess ≤(ε/3)λ. Taking 3/c<ε/3 proves the lemma. The unconditioned argument for m in the center interval is identical with the elementary progression bound (and without the √L factor), so only o(Y) centers fail its tail condition.

## 3. A randomized sieve bound on weighted collisions

Let f(t)=2^(−Ω(t)). On integers t in an interval, f(t) is bounded above by the chance that no prime ≤z=Y^δ independently activated with probability 1/2 divides t. This is just the identity 2^(−ω_(≤z)(t)) for the survival probability, and does not require any conjecture about primes. On that same finite random bank impose the deterministic constraints that both form values avoid inert valuations one.

Precisely, for distinct m=ga and n=gb with g=gcd(m,n), at a collision N=gabt and the values are bt−k_m and at−k_n. The determinant Δ=a k_m−b k_n is nonzero (see the rough-center note). Use an interval for t of length H≍Y³/(gab)≫Y. At an inert prime ℓ≥7 not dividing abΔk_mk_n or the fixed coefficients, the two forbidden sets each have ℓ−1 classes mod ℓ² and are disjoint. Both have nonzero residue mod ℓ, so they are disjoint also from the possible activation test t≡0 mod ℓ. At exceptional primes omit the norm tests, retaining activation. For a fixed realization the forbidden union has at most 3ℓ classes mod ℓ². The upper fundamental lemma therefore applies with fixed dimension 3 and level Y^(1/4); its remainder sum is O(Y^(1/2)(log Y)^2), absorbed since H≫Y. Expectation multiplies the independent local factors.

The expected generic factors have density 1/(2ℓ) from activation at every prime and 2(ℓ−1)/ℓ² from the two norm tests at inert primes. Their product is ≪L^(−3/2), by ordinary and inert-prime Mertens. The exceptional deletion increases this by at most a power of log log Y: the exceptional integer has size Y^O(1), and splitting its prime divisors at (log Y)² gives Σ 1/ℓ ≤ log log log Y+O(1). Thus the sum of f(t) over actual common targets for this center pair is
```
                        ≪ (Y³/(gab)) · L^(−3/2) (log L)^O(1).
```

## 4. Typical targets do not carry many centers

We need the simple uniform bound
```
     sum_{u in [U,2U]} 2^(−Ω(u)) ≪ U/(1+log U)^(1/2)   (U≥1).
```
Use the same independent-prime activation upper bound with z=U^δ and the fundamental lemma, this time with no norm tests. The expected product is ≪(log U)^(−1/2); bounded U is trivial.

Exact additivity gives f(N)=f(g)f(a)f(b)f(t), with no coprimality needed for this factorization. Summing the last collision bound over a,b at scale U=Y/g, and dropping their coprimality for the upper bound, costs
```
       sum_{g≤2Y} f(g)/g · (1+log(2Y/g))^(−1)
                         ≪ L^(−1/2) log L .
```
Indeed, on g∈[2Ye^(−j−1),2Ye^(−j)] apply the uniform weighted bound to obtain a summand ≪(1+j)^(−1)(1+log(2Y)−j)^(−1/2). Split at half the logarithmic range. The finitely short endpoint intervals satisfy the same estimate with the displayed 1's.

Consequently the total f(N)-weighted ordered off-diagonal incidence count is O(Y³ L^(−2)(log L)^O(1)). For a marked target, 1≤2^((41/20)λ) f(N). Unweighting yields
```
      O(Y³ L^(−2+(41/20)log 2) (log L)^O(1)) = o(Y³/√L).
```
This uses −2+(41/20)log 2<−1/2, with room to absorb the log log factors. Thus all but o(I) of the marked incidences are unique among marked incidences. The discarded incidences total o(I), which also bounds any further loss of uniqueness caused by them. This proves the claimed order and the more precise absence of multiplicity in this bank. The upper bound for the whole fixed-ratio family follows by summing the same fixed-form upper bound over m≪X^(1/3), as in the proportional-center obstruction note.

## What actually changed

The rough-center proof spent logarithmic density to lower the *average* common-divisor energy. Here two competing centers force a four-factor decomposition g·a·b·t of the same integer. The typical incident target only has the prime-factor budget of a two-factor product. Charging all four factors multiplicatively, while sieving both form values, is enough to make off-diagonal collisions negligible. No independence between a shifted norm and prime-factor count is assumed.

Archive transfers: [March weighted transitive line](https://github.com/eliottcassidy2000/math/commit/1b7cd42dbb7faa75e4f876155f376653378b2d60) prompted counting weighted paths before forgetting the center label; [July factorial-moment covering](https://github.com/eliottcassidy2000/math/commit/f9a75054e551954d96a5effaaa63f94f469a5dfd) suggested counting a sparse h-subset of divisors rather than sieving the entire factor count directly; [November path-weighted deck](https://github.com/eliottcassidy2000/math/commit/cd2bc6a5e1d123af40ba16111520b8e7ed6c6d66) suggests measuring exactly which multiplicity survives a projection, rather than trusting the raw number of legal preimages. The seminar's fixed chart vs movable chart distinction is why the complete target factorization is retained.

Next: the fixed-ratio log gap is now closed. Use genuinely independent center ratios or a different ansatz for the remaining unrestricted covering question.
