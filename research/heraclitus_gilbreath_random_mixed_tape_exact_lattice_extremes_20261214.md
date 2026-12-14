# The random mixed-strip cap has a three-phase lattice extreme law

**Proved in the prescribed-tape model only.** This sharpens [Euler's golden logarithmic cap law](https://github.com/eliottcassidy2000/abstract-structures/blob/896f33a620da0c9eb3c59242465803be1473b447/cards/marked-ray-escape/gilbreath-mixed-tape-golden-cap-law.md), using [Gauss's exact path envelope](https://github.com/eliottcassidy2000/math/blob/d3ee5ee9aa8b72ffe2c8b2da04bba8ff5ad5246f/research/gilbreath_mixed_mod3_prescribed_binary_tape_sharp_gap_budget_20261214.md) and [Hardy's independent edge surcharges](https://github.com/eliottcassidy2000/math/blob/ff93670b46d7b6364ab75af3e65dcbb18ce90380/research/hardy_gilbreath_mixed_ternary_random_binary_cap_law_20261214.md). The mod-3 tape follows the stationary maximum-entropy no-monochromatic-triple shift, and the odd residue bits mod 4 are independent and fair. Let C_n be the smallest possible largest raw gap for the first n labels at mixed mode c. Measure threshold u in **half-gap** units. For c=+1 set d=2 and for c=−1 set d=1. Let z>1 solve M(z)=(z^d+z^(d+3))/2=φ, where φ is the golden ratio.

For integer u with n z^(-u) bounded above and below by positive constants,
```
Pr(C_n < 2u) = exp(−n z^(−u) A_(u mod 3)) + o(1).
```
The coefficients A for phases 0,1,2 are respectively
```
c=+1: 0.751361626, 0.857325461, 0.770832535
c=−1: 0.789779030, 0.943968816, 0.929647111 .
```
Thus centering at log(n)/log(z) leaves order-one fluctuations with a genuine phase; a single continuous Gumbel curve loses the boundary information. This is neither an all-prime admissibility cost nor a distribution theorem for consecutive primes.

## The exact run mark

Extend any directed path to its full monotone run. Prepending edges makes the transported earlier base positive and congruent to the later base, so it is at least the least positive representative at that later source. Appending edges increases the weight. Thus the cap is exactly the maximum of the full-run weighted sums **plus each run's source base**, not merely sandwiched within one base gap. In half-gap units the edge rewards are independent d or d+3. Conditional on the ternary tape, a chosen source's base is b or b+3, also independent of the rewards in that run, by the incidence map on that interval. Here b is the positive residue modulo 3 of the bit difference in the two adjacent ternary labels (read 0 as −1 and 1 as +1; dividing the even raw gap by 2 cancels the factor 2 in the ternary difference).

Use the six legal triples as states. For bit pairs write v(pair)=1 if equal and φ if unequal. The stationary triple mass and transition are
```
π(abc) = v(ab)v(bc)/(2φ(1+φ²)),
P(abc,bcd)=v(cd)/(φ v(bc)) for legal overlaps, and 0 otherwise.
```
Let Q keep just transitions between triples with the same majority, α_i be the stationary influx into state i from the other majority, and f=1−Q1 be the exit column. Each majority gives a three-cycle, with Q³=φ^(-3)I. Use a diagonal S(z) for the starting triple and E(z) for the ending triple. On rightward runs S has entry (z^b+z^(b+3))/2 from the first two labels and E is identity; on leftward runs S is identity and E has this entry from the last two labels. The orientation is c times the majority, so these prescriptions apply separately to each majority block.

The probability generating function *per possible start* (joint with being an actual run start) is
```
G(z) = α S(z) M(z) [I−M(z)Q]^(-1) E(z) f
     = P_*(z) / (1 − M(z)^3/φ³),
P_* = α S M [I+M Q+M² Q²] E f.
```
It counts the initial edge reward, the run continuation, and the exit, carrying the base from the correct end. This is a one-run transform, not an assumption that different run marks are independent.

## The phase coefficient and Poisson limit

At the positive root z put y=z³ and m(y)=y^d(1+y)^3/(8φ³). The denominator is 1−m(y). The power series in y has a unique dominant simple pole at this y: its positive polynomial has consecutive exponents, so equality in the triangle inequality on the root circle forces zero phase. Put D=y m'(y)=d+3y/(1+y). If p_a=[z^a]P_* and indices are modulo 3, the partial coefficient and tail constants are
```
L_j = D^(-1) Σ_(a≡j mod 3) p_a z^a,
A_j = (L_j + L_(j+1)/z + L_(j+2)/z²)/(1−z^(−3)).
```
The common coefficient asymptotic follows by polynomial division and the simple pole in y on each residue class. The same computation with any fixed entrance state/base gives a uniform O(z^(-u)) bound; alternatively the base is ≤6 and one can use the same Q with its starting row fixed. Enumerating the six starting triples, paths with zero through two same-majority transitions, and fair edge/base choices evaluates the displayed numbers. In both modes L_0=0: a complete interior marked run's half-cap does not land at 0 mod 3, though the exceedance tail of course covers all three phases.

For the maximum, discard runs longer than H=K log n for sufficiently large fixed K; their probability anywhere in the sample is o(1) from the φ^(-H) tail. The edge and source marks of a truncated run are determined by at most H+O(1) raw tape positions. For two possible starts i<j, if the first run has not ended before the second starts they cannot both be actual starts. On the event of two starts the first marked exceedance is already measurable through the triple at j. Given that prefix, the chance of the second exceedance is O(z^(-u)), uniformly: the continuation is the same finite-state chain, and the new mod-4 bits generate the subsequent independent difference rewards, while the at most one affected base or initial reward is bounded. Thus the joint probability is O(z^(-2u)). The joint raw tape is exponentially mixing (a finite primitive Markov chain with independent bit marks). Split into blocks of length floor(sqrt(n)) with gaps K' log n, using K' large enough for both the record truncation and mixing. Exceedances in the discarded positions cost o(1) by the one-start bound. Bonferroni and the pair bound give block hit probability b Pr(one start exceeds)+O(b² z^(-2u)) for b starts. The total pair errors and the cumulative mixing errors tend to zero, so the no-hit probability is the displayed exponential. The two finite-sample boundary runs cost o(1): a truncated run cannot beat the entire underlying run, and a potential crossing start must lie within O(log n) of an endpoint except for the same negligible long-run event.

The source base and the marked triple phase cannot be dropped when claiming an order-one result. This is a stationary strip model, not a fact about the Gilbreath wall.
