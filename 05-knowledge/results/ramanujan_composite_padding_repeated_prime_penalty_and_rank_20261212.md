# Repeated primes penalize the composite heat-padding bound

**Proved.** In the single repeated odd padding-size model, let L=log G and let ρ be the fraction of L carried by prime powers of exponent at least two, counting the full e log ℓ for each such prime. If a nonzero residual agrees on the padded lattice and matches ordinary moments 0 through R, then
```
log(R+2) ≤ [log 5 − ρ(log 5 − (log 14)/2) + o(1)] L/log L .
```
Thus for powerful padding (every exponent at least two), the coefficient in the lower bound for log G is **2/log 14** instead of the general 1/log 5. For padding with o(L/log L) different primes, the lower-bound coefficient improves to 1/log 2. Near saturation of the general log-5 upper bound requires almost all logarithmic mass in single-exponent primes whose log is asymptotic to log L.

The [weighted collision bound](https://github.com/eliottcassidy2000/math/blob/e6589e21b98e5322c127f8dd2417afa15cc715a4/05-knowledge/results/littlewood_composite_padding_divisor_collision_weighted_bound_20261212.md) is the starting point; the unrestricted asymptotic constant is not settled here.

## The exact local polynomial

A colliding visible pair has unsigned divisors u=da, v=db of G, with gcd(a,b)=1 and abd dividing G. Its reduced conductor divides either |a−b| or a+b. Let Y=L/(log L)³ and α=log 2/log Y. The divisor weight for these two integers is bounded by exp(o(L/log L)) times (a+b)^α. To see uniformity, the exponents at primes below Y contribute at most O(Y log L) to log τ for integers up to 2G, and exponents at larger primes contribute at most α times their logarithmic mass. By symmetry this reduces the visible slot bound to the product of
```
F_e(ℓ^α),   F_e(x) = binom(e+2,2) + Σ_(i=1)^e (e−i+1)x^i ,
```
over ℓ^e exactly dividing G, up to exp(o(L/log L)). The constant term counts triples (0,j,t) with j+t≤e; for i>0 one must have j=0 and there are e−i+1 possible t.

Write an allocation of the e labels as a sorted multiset in four types: a,b,shared,unused, with a and b not both present. Cutting the sorted list into prescribed consecutive blocks injects into the product of the smaller allocation sets while preserving the weight. Hence F_(e+f)(x)≤F_e(x)F_f(x). At x=2 the first values are F₁=5, F₂=14, F₃=32. Every e≥2 splits into twos and threes and 32≤14^(3/2), so F_e(2)≤14^(e/2).

For x>1, the function log F_e(x)/(e log x) decreases: write it as 1+log(F_e(x)/x^e)/(e log x), with F_e(x)/x^e>1 strictly decreasing. Therefore for ℓ≥Y the coefficient of e log ℓ/log Y is at most log 5 for e=1, and at most (log 14)/2 for e≥2. At ℓ<Y, the crude F_e(x)≤(e+1)²x^e yields coefficient log 2 plus aggregate error O(Y log L)=o(L/log L). Invisible slots number at most τ(G), with coefficient at most log 2 by the same divisor estimate. Finally a nonzero signed residual annihilating moments 0 through R has at least R+2 distinct sizes by Vandermonde. Combining these statements gives the displayed bound, uniformly in the factorization of G as G→∞.

If ℓ≥L^(1+δ), even the e=1 ratio is smaller by the positive amount log 5−log(3+2^(1+δ))/(1+δ), since log Y≤log L. Primes at most L^(1−δ) fall below Y for each fixed δ>0 and lose at least log 5−log 2. Therefore for every fixed δ>0, a positive logarithmic fraction of repeated prime powers or of primes outside that window forces a strict gap. This is a necessary condition for saturating the count, not a construction of a saturating sequence.

If ω(G)=o(L/log L), the large primes have exponent sum E≤L/log Y; Jensen gives Σ_(ℓ≥Y)log(e+1)≤ω(G)log(1+E/ω(G))=o(L/log L). The small-prime contribution is negligible as before. Now F_e≤(e+1)²x^e everywhere gives the coefficient log 2. This includes prime-power padding, without any maximal-rank assumption.

## A separate exact rank test, not an asymptotic assumption

For every odd G from 3 through 8001, the complete unfiltered residual basis has dimension D(G) and its first D(G) moment rows have full rank over ℚ. The largest basis had 276 columns at G=7245. The [replay](https://github.com/eliottcassidy2000/math/blob/4346eb77865344af1fbdb6d774c178de495c1441/05-knowledge/results/replays/composite_padding_moment_rank_8001.mjs) builds the visible classes by factoring the reduced sum/difference of every divisor pair, adds the invisible slots, and checks the square matrix modulo the prime 1000003. Full rank mod that prime is a certificate of full rational rank, and independence of the first D(G) rows certifies every smaller prefix. The modular arithmetic is exact with integers below the JavaScript safe bound on this range. This gives the same dimension formula max(0,D(G)−R−1) as the [original bounded rank checks](https://github.com/eliottcassidy2000/math/blob/b8c3cdbd73bb113556f34fe6cb66d55d4127aca1/05-knowledge/results/heraclitus_equal_moment_heat_camouflage_odd_padding_rank_20261212.md), on 4,000 consecutive odd padding sizes. A proof for arbitrary G is still open.

The older [exact-denominator clock theorem](https://github.com/eliottcassidy2000/math/blob/8d0b700df76ae181acee391c5d32659826004da7/01-canon/theorems/THM-4056-divisor-phase-compiler-and-duffin-schaeffer-lcm-clock.md) separates divisor addresses from phase labels by explicitly projecting and retaining the gcd. The corresponding retained variable here is the shared divisor d, which counts against the local budget but does not enter a reduced collision. [Ramanujan’s Highly Composite Numbers, §2](https://ramanujan.sirinudi.org/Volumes/published/ram35.html) separates squarefree prime-factor counts using a marked smallest factor and weighted induction; here the bookkeeping charges repeated exponents directly in a different collision polynomial. No transfer of an extremal divisor theorem to heat-signature existence is asserted.

## The full hierarchy by prime multiplicity

The local sum has the exact value F_e(2)=2^(e+2)+(e−3)(e+2)/2. The sequence F_e(2)^(1/e) strictly decreases: for e≥5, F_(e+1)(2)<2F_e(2) and F_e(2)>2^e, giving strict decrease, while the four transitions e=1,2,3,4 follow from 5,14,32,67,135. Thus if every exponent is at least m, the coefficient of L/log L in the moment bound is at most log F_m(2)/m, equivalently the coefficient of log R log log R in the lower bound for log G is at least m/log F_m(2). For m=3 this is 3/log 32, and it increases to 1/log 2. More generally each e can be charged exactly log F_e(2)/e against its share of logarithmic mass (for small primes the coefficient log 2 is no larger). This refinement is independent of the rank checks.
