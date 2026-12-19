# Consecutive primes in logarithmically shrinking golden carry chambers

**Result.** Fix a badly approximable real γ (in particular, half the golden rotation used in the carry construction) and an integer m≥2. There are a constant c>0 and an integer k, depending only on γ and m, with the following property. Put D=lcm(2W, ∏_{p≤k}p). For sufficiently large X, any arc J in R/Z of length 0<w≤1/2 admits m genuinely consecutive primes in [X,2X+O_m(log X)] satisfying

* every own-root phase {γ(p+1)} is in J;
* every entry of their integer half-gap difference triangle is >H and divisible by W;
* all comparisons in the triangle point to the right, whenever a comparison exists;

provided W is a positive integer, H≥0, and
```
1 + H + D²/w ≤ c log X.
```
The threshold on X is uniform over J,W,H in this range. The number of distinct such starting primes is ≫_{γ,m} w X/(log X)^k. In particular, for fixed m and W, every arc of width C/log X works with H a small constant times log X, simultaneously in the sense that each arc has its own block in the same scale interval.

This joins [Euler's unconditional high interior triangles](https://github.com/eliottcassidy2000/math/blob/2b1ede7d2721fd1040a0b3e551d3623ff7be3a21/research/euler-gilbreath-actual-consecutive-prime-blocks-invisible-deep-height.md) to the [conditional carry-chamber result for arbitrary shapes](https://github.com/eliottcassidy2000/math/blob/49141786acbdcdd5e2bf4c9afeac1ab728877797/research/heraclitus-gilbreath-relative-prime-correlation-and-actual-adjacency.md). The key extra step is to use Maynard's consecutive-prime clause, not to enforce a growing CRT modulus of interlopers. The selected shape need not be a prescribed gap word.

## A thin phase return after an arbitrary height threshold

Bad approximation gives ||q(γD)|| ≥ c_γ/(Dq) for every q≥1. Consequently consecutive convergent denominators of γD have ratio O_γ(D). Let 0<e<1/4 and take the first denominator q≥8/e. Its upper bound is O_γ(D/e). The first q iterates of the rotation γD lie within 1/q of the mesh of step 1/q, by comparison to its reduced convergent. Thus *every translate* of this q-point orbit segment meets the interval ||phase||<e. Starting after 4H/D+1 gives a positive multiple d of D with
```
d>4H,   ||γd||<e,   d ≪_γ 1+H+D²/e.
```
Fix k large enough for Maynard to deliver m primes with density parameter 1/2, and use integer T=2m. Take e=w/(8T^k) and offer h_i=d T^i for i=1,...,k. Then every phase displacement γh_i has magnitude <w/8 on the circle. If the seed phase {γ(n+1)} belongs to the central half I of J, all offered phases lie in J. The largest offset is O_{γ,m}(1+H+D²/w), and by choosing c small it meets the diameter requirement of Maynard's consecutive clause. The forms n+h_i are admissible: at primes ≤k they all share a single forbidden residue, and at any larger prime they cannot cover all classes.

Every subsequence of m offers has the promised integer geometry. In a consecutive segment of r+1 selected offsets, the last offset h dominates all preceding offsets, each of which is at most h/T. The signed difference of order r (1≤r≤m−1) is at least (1−(2^r−1)/T)h if one discards the finer spacing; instead retaining that spacing from the end gives the bound
```
h (1 − ∑_{j=1}^r binom(r,j) / T^j) = h (2 − (1+1/T)^r) > h/3.
```
We have h≥dT, so dividing by two leaves >H. Order r entries are half of these signed differences because every preceding comparison is positive. Translation cancels, and every h_i is a multiple of 2W. This works for every possible set of prime survivors; there is no requirement to force a particular survivor.

## Why the prime sieve sees this small arc

Use [Maynard, Hypothesis 1 and Theorem 3.1, specifically the consecutive clause and its proof (6.13)](https://arxiv.org/pdf/1405.2593#page=9) with a=1, B=1, all primes, θ=1/10, and A={n: {γ(n+1)}∈I}. Theorem 3.1 is applied scale by scale with uniform estimates.

1. For q≤X^θ use the Erdős–Turán inequality in each class, truncating at floor(√X/q). At frequency j the geometric sum is O_γ(jq) by bad approximation. This gives absolute discrepancy O_γ(√X) per class, uniformly in the arc and residue, and total O_γ(X^(1/2+θ)). Since w≫1/log X, this meets Hypothesis 1(1) with every required log saving. The same estimate gives Hypothesis 1(3) because |I|X/q≫X^(1−θ)/log X.
2. In the i-th form, write p=n+h_i. The restriction becomes a translated arc for {γp}, in a reduced residue class mod q, on [X+h_i,2X+h_i). For [Y,Y']⊆[X+h_i,2(X+h_i)], [Baker–Zhao Theorem 4](https://www.impan.pl/shop/publication/transaction/download/product/91347#page=4) is uniform in the angular arc and endpoint with lower endpoint Y=X+h_i. The last convergent denominator at most Y^(3/4) is comparable to Y^(3/4), and its successor exceeds Y^(3/4), so their approximation condition holds. Their bound includes q≤X^(1/10), with arbitrary log savings. If an arc wraps, split it at the endpoint of the circle. Partial summation and removal of proper prime powers give main term |I| (li(2X+h_i)−li(X+h_i))/φ(q). Converting to the exact q=1 count divided by φ(q) costs at most another logarithm after summing. The estimates are uniform in h_i under the declared diameter cap. As w≫1/log X, they prove Hypothesis 1(2) with room to spare.
3. The same q=1 estimate gives a prime count (1+o(1)) #A(X)/log X for each form. Thus the normalized density is ≥1/2. The consecutive clause gives ≫_{γ,m} wX/(log X)^k shifts with ≥m genuinely consecutive primes among the offers. Take m successive survivors. A given first prime can come from at most k shifts since it has only k possible offsets at this scale. This proves the asserted count of distinct starts.

For fixed W and m the scale 1/log X cannot be improved in order if one keeps the O(log X) diameter: two positions with phases in the same arc have ||γ(p'-p)||≤w, so p'−p≥c_γ/w. Also the maximum cell is at most the prime span (absolute differences of nonnegative cells do not increase their maximum). Thus the logarithmic height and reciprocal-log width are order-sharp in this logarithmic diameter regime. This does not bound how close a hot block can get to the prime-2 wall in difference coordinates. A long carry certificate must use more than actual interior prime adjacency, absolute cell heights, and a phase observation at this scale.

For a family of depth-K carry chambers, insert the *actual chamber width* w; there is no automatic identification w=2^(−K) for the smallest chambers. No Hardy–Littlewood or prime-pair asymptotic is used.
