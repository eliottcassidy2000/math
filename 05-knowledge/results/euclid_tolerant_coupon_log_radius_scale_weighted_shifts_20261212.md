# The full tolerant divisor law at radius o(m/log m)

The [near-linear trimmed short bank](https://github.com/eliottcassidy2000/math/commit/679be01f0567fd3ad59edb3bead681f21ff1d271) and the concurrent [growing-moment bound](https://github.com/eliottcassidy2000/math/commit/f6cc6d52b18c0a06d7c48211ec90361b42a17f23) can be sharpened by not assigning a single close-shift cutoff to every orbit. The complete divisor probability, with relative error and the same center for Poissonized and fixed-size banks, holds for
```
r=o(m/log m).
```
It also holds for r≤c_0 m/log m for a sufficiently small absolute c_0 by keeping constants below. No sharp threshold is claimed. In the notation of the previous notes the probability is
```
(1+o(1)) exp(−e^(−x)) ∏_(d proper|m, m/d odd) (1−2^(−d))^N_d
```
at Λ=2^(m−1)(log N_m+x)/(mV_r), with x fixed. This is not the adaptive rectangle problem.

## A uniform overlap bound for every distance layer

Write ε=r/m; assume r≥1 and ε small. At center distance j let a=ceil(j/2). A shell of deficit ℓ from the outer radius costs at most (2ε)^ℓ relative to the ball, by successive binomial ratios. If ℓ≤j, the support must hit at least ceil((j−ℓ)/2) of the differing coordinates. The chance is at most 2^j ε^ceil((j−ℓ)/2) by a union bound on specified hit sets in a uniform fixed-size mask. The exponent ℓ+ceil((j−ℓ)/2) is at least a+floor(ℓ/2). Thus the sum of shell bounds is O(2^j ε^a), since ∑ 2^ℓ ε^floor(ℓ/2) stays bounded. The deeper tail ℓ>j is smaller, giving the uniform bound
```
| B_r(x) ∩ B_r(y) | / V_r ≤ C (4ε)^ceil(j/2).
```
Unlike a fixed falling-moment statement, the constant C is independent of a.

## Pay for a shift at its own distance scale

For an orbit of half-period d, put M_a equal to the number of nonidentity shifts within physical distance 2a, and set
```
θ=8ε,    W=max_(1≤a≤r) M_a θ^a.
```
Total relative intersections at a center are bounded by C W: apply the uniform estimate and sum 2^(−a) times the weighted maxima. Cauchy–Schwarz gives a union-volume fraction of at least 1/(1+CW). For W≤1/(4C) this is at least 4/5. Such orbits with any internal distance ≤4r can be discarded by the previous broad census: at most 2^(d/3+o(d)) words, counted from their primitive-block disagreements, and miss probability at most 2^(−(4/5−o(1))d). We apply this for d>m^(1/4), making the o(d) uniform.

If W>1/(4C), choose a scale a attaining it and bucket its M_a in [M,2M). The near rotations have distinct projections mod d, because their complementary partners are too far to also be near. Two projected shifts have spacing at most d/M; their difference corresponds to a shift of physical distance at most 4a and gcd at most d/M. Specifying this shift, its disagreements and the free bits on its cycles bounds the bucket by
```
2^(d/M) · exp(O((a+1)log m)).
```
The volume bound gives miss exponent at least c d/(Mθ^a). Its θ^(−a) factor first pays for d/M in the count, and the remaining exponent is Ω(θ^(−a)) because M≤2d. It then pays for the defect-position cost at the *same a*: uniformly for a≥1, (a+1)θ^a log m=O(θ log m)=o(1). Summing over polynomially many choices of period, scale and bucket leaves negligible error, even relative to the short divisor factor. If r≤c_0m/log m, take c_0 sufficiently small to pay the same constants and the final polynomial sum. This avoids spending the largest shell cutoff on a close-shift witness whose overlap is much smaller.

## Relative short factor and bulk

Keep the short cutoff R=m^(1/4). Different short words have distance at least m/lcm(d,e)≥m/R². The uniform overlap bound now gives total shared Poisson intensity among exp(O(R)) short centers at most exp(O(R)−Ω((m/R²)log(1/ε))), stretched-exponentially small. Trim shared sites and add independent replacement increments as in the earlier note. This gives the independent short product with negligible additive error against its m^(−o(1)) size. Replacing exact short-time factors by (1−2^(−d))^N_d costs o(1) in their log since log N_m=m log 2−O(log m) and R=o(m). The discarded divisor tail remains negligible.

All retained d>R classes have internally disjoint balls and separation >4r. The intermediate d<m miss sum is polynomially small by the exact-volume bound O(m^(d/m)/d) per divisor and log convexity. Remove the exp(o(m)) good full classes near the short bank, using V_(2r)=exp(o(m)). Their missed probability is exponentially small. Bulk overlap tuples still have count N_m^(t−1)exp(o(m)) and miss probability at most N_m^(−t)exp(O_t(r)), because each ball can meet at most one ball of any other good orbit. Disjoint tuples give the Poisson(e^(−x)) miss law and the remaining bulk is independent of the trimmed short bank. These are unchanged factorial-moment and Poisson-bracketing steps; only the weighted near-shift exclusion and the short trim needed larger-radius accounting.
