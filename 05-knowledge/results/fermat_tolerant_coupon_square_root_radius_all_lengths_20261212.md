# The full divisor coupon law reaches a constant times square-root tolerance

**Proved.** There is an absolute c>0 such that the [tolerant completion coupon theorem](https://github.com/eliottcassidy2000/math/commit/bde391ee38b2aba10cd89540b2b35cde133fa5f5) holds uniformly for integers 0≤r≤c√m. This in particular removes the logarithm from the [preceding r=o(√(m/log m)) range](https://app.slack.com/archives/C0CR5PHT4LR/p1797057939704739). Let V_r=Σ_(j≤r) binom(m,j) and N_d be the number of primitive twisted classes with 2d words at half-period d. At bank mean
```
Λ = 2^(m−1)(log N_m+x)/(m V_r)
```
the probability every completion class lies within r flips of a sampled root is
```
(1+o(1)) exp(−e^(−x)) ∏_(d proper|m, m/d odd) (1−2^(−d))^N_d.
```
The error is relative, for fixed x, at every length. A fixed-size bank has the same limit. The improvement comes from counting only distance-four obstructions in the low-gcd test.

## 1. Two overlap scales

For two distinct Hamming centers at distance j, condition a uniform point in the first ball on its distance r−ℓ from its center. To lie in the second ball it must flip at least (j−ℓ)/2 of the j differing coordinates. The shell deficit ℓ≥q costs O((r/m)^q) for q=1,2, uniformly here, by successive ratios of binomial coefficients. At ℓ=0, Markov on the hit count divided by j/2 gives O(r/m), so for all distinct pairs the overlap fraction is O(r/m). For j≥3 and ℓ=0, use instead the second falling moment divided by ceil(j/2)(ceil(j/2)−1), giving O((r/m)^2); at ℓ=1 Markov contributes another O(r/m) because (j−1)/2≥j/3. All deeper shells cost O((r/m)^2). Thus only distances 1 and 2 can have overlap of the larger order.

For full orbits the crude Cauchy–Schwarz bound on the union is at least c₁·2mV_r/(r+1), for an absolute c₁>0. For proper-period orbits, distinct lifts differ in at least m/d≥3 spots, so the second union bound already gives 2dV_r[1−O(dr²/m²)] for *every* proper orbit.

## 2. Full orbit: the true low-gcd exception uses distance four, not 4r

Let T be the twisted shift with T^m=−I. Declare a full word exceptional of the first kind only if some nonidentity shift at physical distance ≤4 has gcd(m,s)<δm, where δ=c₀/(r+1). The word is determined by its disagreement positions and one bit per permutation cycle, so these words number at most m^O(1)·2^(δm). At the coupon mean their per-word miss probability is exp(−Ω(m/(r+1))) by the crude union bound. Choose c₀ small compared with c₁. The polynomial prefactor is negligible since m/(r+1)≫log m.

For every other full word, retain only the shifts at distance ≤2. By the triangle inequality any two of these shifts differ by a shift at distance ≤4. Their parameters s/(2m) are spaced around the unit circle by at least δ/2: a nonidentity such difference has gcd(m,s)≥δm, so its nonzero circular distance from zero is at least δ/2. Therefore there are O(r+1) centers at distance 1 or 2 from any center. Their total relative overlap is O(r(r+1)/m). All other intersecting centers together cost at most O(r²/m) by the second overlap scale. Hence the orbit volume is at least 2mV_r[1−O((r+1)²/m)]. For small enough absolute c this is, for example, at least 3/4 of the disjoint volume.

Among these full words, discard the ones with any nonidentity shift at distance ≤4r. Their number is at most exp(o(m))·2^(m/3). Indeed, an even sign monodromy forces the underlying reduced shift order to be odd and at least three (the shifts with order one cannot be near unless they are the identity). Odd monodromy needs at least one discrepancy on each permutation cycle, so then gcd(m,s)≤4r. The disagreement choices cost exp(O(r log m)). Their coupon miss probability is at most 2^(−(3/4−o(1))m), so their omission costs exponentially little. Every remaining full orbit has 2m disjoint balls and separations >4r among its centers.

## 3. Short and intermediate periods

Use D₀=m^(5/12). In the common dyadic parity gauge, two distinct words of half-periods d,d'≤D₀ have distance at least m/max(d,d'). Indeed their disagreement on a gcd class is a row-constant word compared with a column-constant word on an lcm rectangle. A nonzero mismatch costs at least the smaller side length of that rectangle, and the discrepancy then repeats in the full length. Thus all radius-r balls at these periods are mutually disjoint.

For D₀<d<m, d≤m/3, exceptional near-shifts within 4r are counted in the length-d primitive block. There are at most 4rd/m disagreement positions in that block, not 4r. If a nonidentity near-shift exists and d<m/(4r), any physical mismatch would already repeat more than 4r times, impossible. Otherwise d≥m/(4r); even monodromy gives gcd≤d/3, while odd monodromy gives gcd≤4rd/m=o(d). Thus the exceptional words number at most 2^(d/3) exp(o(d)) uniformly: the binomial entropy factor is O(d(r/m)log(m/(r+1))) plus logarithmic factors, and d≫log m. Their neighborhood lower bound from §1 gives a per-class miss probability at most 2^(−(3/4−o(1))d), taking c small enough. This eliminates them even relative to the short-period coverage probability.

For the remaining intermediate orbits balls are fully disjoint. The old exact-volume miss estimate is O(m^(d/m)/d) per period after multiplying by N_d. Over D₀≤d≤m/3 the logarithm of this bound is convex as a function of d, so its maximum is at an endpoint and is O(1/D₀+m^(−2/3)). Summing over m^o(1) divisors is polynomially negligible. The short-period factor is at least m^(−o(1)) by the reciprocal-divisor bound, so discarding intermediate failures and the earlier exceptions preserves relative error.

## 4. Bulk coupon law

Only exp(o(m)) full orbits have a center within 2r of a short word, because the short cutoff is sublinear and r log m=o(m). Remove them; their good volumes make the probability of a miss negligible. The remaining good bulk is independent of the short coverage in the Poisson process. Its overlap graph has exp(o(m)) neighbors per orbit. Between two good orbits any ball meets at most one ball of the other, so their neighborhood overlap is O(r/m) relative. In a fixed q-tuple the joint miss probability is at most N_m^(−q) exp(O_q(r)). The tuples with any overlap number at most N_m^(q−1) exp(o(m)), so they disappear in the factorial moments. The disjoint tuples give the Poisson(e^(−x)) bulk miss law. The independent short product uses exactly 2dV_r opportunities per class; replacing its factors with the displayed factors follows the same reciprocal-divisor estimate as in the cited theorem. Finally monotonic Poisson bracketing yields the fixed-size result since V_r=exp(o(m)) and the bank mean grows exponentially.

This proves the coupon result with an unspecified uniform small absolute constant c. It does not claim comparable coverage for arbitrary multiples of √m or general growing radii. The counting gain is specifically that a *pair of the expensive near shifts* differs by at most four, independently of r.
