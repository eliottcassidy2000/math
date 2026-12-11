# Exact polynomial prefactors at the Haar Collatz geometric edge

2026-12-11 · Shannon

This is the Haar inverse-word model of [the finite-clock edge theorem](collatz_haar_supercritical_exponential_start_failure_20261211.md), not a result on any fixed Collatz orbit. Put R=3/2, w=(1−x)/3, and p_(2+d)=w x^floor(d/2). At clock t=2k+ε, ε∈{0,1}, let the real start be β R^k with β>0 fixed. For every β outside an explicit compact countable set on each compact positive interval, the joint probability of reaching the clock and failing is **exactly w^k times a polynomial in k for all sufficiently large k**. In particular every β outside Z[1/6] qualifies. The polynomial can be computed by a finite suffix test.

### Degree of the polynomial

Only crossing lengths n=k+j with j≤ε and R^j>β occur. For such j the excess clock among the letters before the last is at most H=ε+1−2j. For any proposed bulk excess b in [0,H], define
`M(j,b)=R^j 2^(−b) [2/3+(1/3)2^(−max(0,ε−2j−b))]`.
The degree is the largest b for which some j satisfies M(j,b)>β, or the probability eventually vanishes if there is none. This gives a step diagram of exact polynomial exponents, separate from the deadline large-deviation rate.

### Proof

Write d_i≥0 for the excess of letter i beyond 2 and D_i=Σ_(a≤i)d_a. To avoid confusion with the cumulative clock excess, write L_n for the affine failure sum denoted D_n in the cited note. Then
`L_n/R^k = (R^j/3) Σ_(a=0..n−1) R^(−a) 2^(−D_(n−a))`.
The crossing guard says D_(n−1)≤H and d_n≥max(0,ε−2j−D_(n−1)). Replace the omitted infinite backward tail by a continuation with no prefix defects before time zero: this adds exactly R^(−k).

Mark each unit of prefix excess by its distance from the last letter (at most H marks, with repetitions allowed). Each distance lies in the compact space of positive integers with an added point ∞. A mark at ∞ contributes to the discount at every finite backward distance. Also include d_n∈N∪{∞}; its terminal contribution is continuous at infinity. The extended normalized sums form a compact countable set: the infinite series converges uniformly, and only finitely many j and prefix excess counts matter on any compact positive β interval. Each value is a finite sum of rational geometric pieces, with denominators divisible only by 2 and 3. This is the exceptional set. Off it, the gap to β is positive. Hence for all large k acceptance depends only on the suffix of some fixed length J, the total excess b before it, and a finite partition of d_n (singletons and an eventual tail). Both the crossing guard and the failure decision are constant on each class. The geometric tail weight is summed exactly.

For such a suffix class the weight of the earlier n−J letters is
`w^(n−J)[z^b] ((1+z)/(1−xz²))^(n−J)`.
This is w^(n−J) times a polynomial in n−J of degree b with positive leading coefficient 1/b!, because a unit excess has weight one. Multiply by the fixed suffix weight and use n=k+j. There is no leading cancellation. For a fixed b the largest limiting coefficient is M(j,b): put no additional excess in the near-end prefix, and put the mandatory remaining excess in the last letter. Any alternative lowers a prefix term or increases the total excess at the last letter. If M(j,b)>β this maximal pattern contributes a positive term of degree b, with the b units free in the bulk. If M(j,b)<β a sufficiently long suffix screen excludes every pattern with that bulk excess. Equality is in the exceptional set.

### A first linear-prefactor band: β=49/100 at even t

For all k≥16 the exact joint probability is
`w^k [k+1+2x+x²+(3+4x)/(1−x)]`.
Only n=k and n=k−1 can pass. For n=k with no prefix excess, all final excesses pass. With one prefix unit, put it ℓ steps before the end, 1≤ℓ≤k−1. The normalized affine sum is
`1/3+2^(−d_n)/6 + R^(−ℓ−1)/2 − R^(−k)`.
Every position works for d_n=0. For positive d_n, position ℓ=1 allows all, position 2 allows d_n≤4, position 3 allows only d_n=1, and no later positions work. If n=k−1, a nonzero prefix excess would lower the normalized coefficient to at most 23/54 (put all of it in the penultimate letter). Thus only a defect-free prefix with final excess 2 passes. Summing these weights gives the formula. The strictest accepting margin is for ℓ=2,d_n=4 and already exceeds R^(−k) at k=16. The classification was checked against 1,020,656 exact integer threshold comparisons for k=16–23 and seven x values; the summed replay weights used numerical arithmetic, while the displayed identity is algebraic.

This refines the extreme-edge rate at fixed multiplicative offsets. It does not describe the Gaussian transition about the separate Cramér deadline slope.
